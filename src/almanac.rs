//! High-level nautical almanac engine parallelized with [`rayon`].
//!
//! Computes hourly Sun, Moon, Aries (`AHso`), and 4 navigational planets (Venus, Mars, Jupiter,
//! Saturn) for a single day or an entire year in parallel across all CPU cores.

use crate::astrometry::{
    ApparentPosition, GeocentricContext, moon_semidiameter_arcmin, sun_semidiameter_arcmin,
};
use crate::spk::{SpkKernel, naif};
use crate::time::{TimeScale, gregorian_to_jd, jd_to_gregorian};
use crate::Result;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::path::Path;

/// One hourly row of nautical ephemeris data (00h to 24h UT1).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HourlyRow {
    pub hour: u32,
    pub gast_deg: f64,
    pub sun: ApparentPosition,
    pub moon: ApparentPosition,
    pub venus: ApparentPosition,
    pub mars: ApparentPosition,
    pub jupiter: ApparentPosition,
    pub saturn: ApparentPosition,
}

/// Complete daily nautical ephemeris page (25 hourly rows: 00h..=24h UT1).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DailyEphemeris {
    pub year: i32,
    pub month: u32,
    pub day: u32,
    pub jd_ut1_0h: f64,
    pub sun_sd_arcmin: f64,
    pub moon_sd_0h_arcmin: f64,
    pub moon_sd_12h_arcmin: f64,
    pub rows: Vec<HourlyRow>,
}

/// High-level thread-safe ephemeris engine (`Send + Sync`).
pub struct EphemerisEngine {
    pub spk: SpkKernel,
    pub ts: TimeScale,
}

impl EphemerisEngine {
    /// Load `de440s.bsp` and `finals2000A.all` from disk.
    pub fn load<P1: AsRef<Path>, P2: AsRef<Path>>(bsp_path: P1, finals_path: P2) -> Result<Self> {
        let spk = SpkKernel::open(bsp_path)?;
        let ts = TimeScale::from_finals2000a(finals_path)?;
        Ok(Self { spk, ts })
    }

    /// Compute one full day (00h..=24h UT1, 25 hourly snapshots).
    pub fn compute_day(&self, year: i32, month: u32, day: u32) -> Result<DailyEphemeris> {
        let jd0 = gregorian_to_jd(year, month, day, 0, 0, 0.0);
        let mut rows = Vec::with_capacity(25);

        for hour in 0..=24u32 {
            let t = self.ts.from_jd_ut1(jd0 + (hour as f64) / 24.0);
            let ctx = GeocentricContext::at(&self.spk, t)?;
            rows.push(HourlyRow {
                hour,
                gast_deg: ctx.gast_deg,
                sun: ctx.observe_body(&self.spk, naif::SUN)?,
                moon: ctx.observe_body(&self.spk, naif::MOON)?,
                venus: ctx.observe_body(&self.spk, naif::VENUS)?,
                mars: ctx.observe_body(&self.spk, naif::MARS_BARYCENTER)?,
                jupiter: ctx.observe_body(&self.spk, naif::JUPITER_BARYCENTER)?,
                saturn: ctx.observe_body(&self.spk, naif::SATURN_BARYCENTER)?,
            });
        }

        let sun_sd_arcmin = sun_semidiameter_arcmin(rows[12].sun.dist_km);
        let moon_sd_0h_arcmin = moon_semidiameter_arcmin(rows[0].moon.hp_arcmin);
        let moon_sd_12h_arcmin = moon_semidiameter_arcmin(rows[12].moon.hp_arcmin);

        Ok(DailyEphemeris {
            year,
            month,
            day,
            jd_ut1_0h: jd0,
            sun_sd_arcmin,
            moon_sd_0h_arcmin,
            moon_sd_12h_arcmin,
            rows,
        })
    }

    /// Compute an entire calendar year (365 or 366 days) **in parallel across all CPU cores using `rayon`**.
    pub fn compute_year_parallel(&self, year: i32) -> Result<Vec<DailyEphemeris>> {
        let jd_start = gregorian_to_jd(year, 1, 1, 0, 0, 0.0);
        let jd_next_year = gregorian_to_jd(year + 1, 1, 1, 0, 0, 0.0);
        let n_days = (jd_next_year - jd_start).round() as usize;

        (0..n_days)
            .into_par_iter()
            .map(|offset| {
                let (y, m, d, _, _, _) = jd_to_gregorian(jd_start + offset as f64);
                self.compute_day(y, m, d)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::time::Instant;

    #[test]
    fn test_compute_full_year_parallel_2027() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let bsp_path = root.join("data/de440s.bsp");
        let finals_path = root.join("data/finals2000A.all");
        if !bsp_path.is_file() || !finals_path.is_file() {
            return;
        }
        let engine = EphemerisEngine::load(&bsp_path, &finals_path).unwrap();
        let t0 = Instant::now();
        let days = engine.compute_year_parallel(2027).unwrap();
        let elapsed = t0.elapsed();
        assert_eq!(days.len(), 365);
        assert_eq!(days[0].month, 1);
        assert_eq!(days[0].day, 1);
        assert_eq!(days[364].month, 12);
        assert_eq!(days[364].day, 31);
        println!(
            "Computed full year 2027 (365 days x 25h x 6 bodies) in {:.1} ms on {} threads",
            elapsed.as_secs_f64() * 1000.0,
            rayon::current_num_threads()
        );
    }
}
