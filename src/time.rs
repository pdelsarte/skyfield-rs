//! Astronomical time scales: JD, UT1, UTC, TT, TDB, `finals2000A.all` parser,
//! Earth Rotation Angle (ERA), GMST and GAST (IAU 2006).

use crate::frames::{
    ARCSEC_TO_RAD, RAD_TO_DEG, TWO_PI, equation_of_equinoxes, mean_obliquity_iau2006,
    nutation_iau2000b,
};
use crate::Result;
use std::path::Path;

/// Julian Date of J2000.0 epoch (2000-01-01 12:00:00 TT).
pub const JD_J2000: f64 = 2451545.0;

/// MJD offset: `JD = MJD + 2400000.5`.
pub const MJD_OFFSET: f64 = 2400000.5;

/// Seconds per Julian day.
pub const SECONDS_PER_DAY: f64 = 86400.0;

/// Julian days per Julian century.
pub const DAYS_PER_CENTURY: f64 = 36525.0;

/// TT - TAI offset in seconds (exact by definition).
pub const TT_MINUS_TAI: f64 = 32.184;

/// Leap seconds table: `(MJD of UTC 00:00:00 start, TAI - UTC in seconds)`.
const LEAP_SECONDS: &[(f64, f64)] = &[
    (41317.0, 10.0), // 1972-01-01
    (41499.0, 11.0), // 1972-07-01
    (41683.0, 12.0), // 1973-01-01
    (42048.0, 13.0), // 1974-01-01
    (42413.0, 14.0), // 1975-01-01
    (42778.0, 15.0), // 1976-01-01
    (43144.0, 16.0), // 1977-01-01
    (43509.0, 17.0), // 1978-01-01
    (43874.0, 18.0), // 1979-01-01
    (44239.0, 19.0), // 1980-01-01
    (44786.0, 20.0), // 1981-07-01
    (45151.0, 21.0), // 1982-07-01
    (45516.0, 22.0), // 1983-07-01
    (46247.0, 23.0), // 1985-07-01
    (47161.0, 24.0), // 1988-01-01
    (47892.0, 25.0), // 1990-01-01
    (48257.0, 26.0), // 1991-01-01
    (48804.0, 27.0), // 1992-07-01
    (49169.0, 28.0), // 1993-07-01
    (49534.0, 29.0), // 1994-07-01
    (50083.0, 30.0), // 1996-01-01
    (50630.0, 31.0), // 1997-07-01
    (51179.0, 32.0), // 1999-01-01
    (53736.0, 33.0), // 2006-01-01
    (54832.0, 34.0), // 2009-01-01
    (56109.0, 35.0), // 2012-07-01
    (57204.0, 36.0), // 2015-07-01
    (57754.0, 37.0), // 2017-01-01
];

/// Convert a proleptic Gregorian calendar date to Julian Date.
pub fn gregorian_to_jd(year: i32, month: u32, day: u32, hour: u32, minute: u32, second: f64) -> f64 {
    let (y, m) = if month <= 2 {
        (year - 1, month as i32 + 12)
    } else {
        (year, month as i32)
    };
    let a = y.div_euclid(100);
    let b = 2 - a + a.div_euclid(4);
    let jd_day = (365.25 * (y + 4716) as f64).floor()
        + (30.6001 * (m + 1) as f64).floor()
        + day as f64
        + b as f64
        - 1524.5;
    let frac = (hour as f64 + (minute as f64 + second / 60.0) / 60.0) / 24.0;
    jd_day + frac
}

/// Convert Julian Date back to Gregorian `(year, month, day, hour, minute, second)`.
pub fn jd_to_gregorian(jd: f64) -> (i32, u32, u32, u32, u32, f64) {
    let z = (jd + 0.5).floor();
    let f = (jd + 0.5) - z;
    let a = if z < 2299161.0 {
        z
    } else {
        let alpha = ((z - 1867216.25) / 36524.25).floor();
        z + 1.0 + alpha - (alpha / 4.0).floor()
    };
    let b = a + 1524.0;
    let c = ((b - 122.1) / 365.25).floor();
    let d = (365.25 * c).floor();
    let e = ((b - d) / 30.6001).floor();

    let day = (b - d - (30.6001 * e).floor()) as u32;
    let month = if e < 14.0 { (e - 1.0) as u32 } else { (e - 13.0) as u32 };
    let year = if month > 2 { (c - 4716.0) as i32 } else { (c - 4715.0) as i32 };

    let total_secs = f * SECONDS_PER_DAY;
    let hour = (total_secs / 3600.0).floor() as u32;
    let rem = total_secs - (hour as f64) * 3600.0;
    let minute = (rem / 60.0).floor() as u32;
    let second = rem - (minute as f64) * 60.0;

    (year, month, day, hour, minute, second)
}

/// Espenak & Meeus polynomial approximation for `Delta T = TT - UT1` (seconds)
/// used outside the IERS `finals2000A.all` span (1850–1973 and future years).
pub fn delta_t_espenak_meeus(decimal_year: f64) -> f64 {
    let y = decimal_year;
    if y < 1860.0 {
        let t = y - 1800.0;
        13.72 - 0.332447 * t + 0.0068612 * t * t + 0.0041116 * t.powi(3)
            - 0.00037436 * t.powi(4)
            + 0.0000121272 * t.powi(5)
            - 0.0000001699 * t.powi(6)
            + 0.000000000875 * t.powi(7)
    } else if y < 1900.0 {
        let t = y - 1860.0;
        7.62 + 0.5737 * t - 0.251754 * t * t + 0.01680668 * t.powi(3)
            - 0.0004473624 * t.powi(4)
            + t.powi(5) / 233174.0
    } else if y < 1920.0 {
        let t = y - 1900.0;
        -2.79 + 1.494119 * t - 0.0598939 * t * t + 0.0061966 * t.powi(3) - 0.000197 * t.powi(4)
    } else if y < 1941.0 {
        let t = y - 1920.0;
        21.20 + 0.84493 * t - 0.076100 * t * t + 0.0020936 * t.powi(3)
    } else if y < 1961.0 {
        let t = y - 1950.0;
        29.07 + 0.407 * t - t * t / 233.0 + t.powi(3) / 2547.0
    } else if y < 1986.0 {
        let t = y - 1975.0;
        45.45 + 1.067 * t - t * t / 260.0 - t.powi(3) / 718.0
    } else if y < 2005.0 {
        let t = y - 2000.0;
        63.86 + 0.3345 * t - 0.060374 * t * t + 0.0017275 * t.powi(3)
            + 0.000651814 * t.powi(4)
            + 0.00002373599 * t.powi(5)
    } else if y < 2050.0 {
        let t = y - 2000.0;
        62.92 + 0.32217 * t + 0.005589 * t * t
    } else if y < 2150.0 {
        -20.0 + 32.0 * ((y - 1820.0) / 100.0).powi(2) - 0.5628 * (2150.0 - y)
    } else {
        let u = (y - 1820.0) / 100.0;
        -20.0 + 32.0 * u * u
    }
}

/// TDB - TT in seconds (Fairhead & Bretagnon / USNO Circular 179, accurate to ~20 microseconds).
#[inline]
pub fn tdb_minus_tt_seconds(jd_tt: f64) -> f64 {
    let t = (jd_tt - JD_J2000) / DAYS_PER_CENTURY;
    let g = (357.5277233 + 35999.05034 * t).to_radians();
    0.001657 * g.sin() + 0.000014 * (2.0 * g).sin()
}

/// TimeScale holding IERS `finals2000A.all` DUT1 table (`Send + Sync`).
#[derive(Debug, Clone, Default)]
pub struct TimeScale {
    /// Sorted `(mjd, dut1_seconds)` from IERS `finals2000A.all`.
    dut1_table: Vec<(f64, f64)>,
}

impl TimeScale {
    /// Create a TimeScale without IERS file (uses Espenak & Meeus polynomials everywhere).
    pub fn builtin() -> Self {
        Self::default()
    }

    /// Load IERS `finals2000A.all` (Bulletin A) from disk.
    pub fn from_finals2000a<P: AsRef<Path>>(path: P) -> Result<Self> {
        let text = std::fs::read_to_string(path)?;
        Ok(Self::parse_finals2000a(&text))
    }

    /// Parse IERS `finals2000A.all` content.
    /// Format (fixed columns, 0-based):
    /// - MJD: cols 7..15
    /// - UT1-UTC (Bulletin A): cols 58..68
    pub fn parse_finals2000a(text: &str) -> Self {
        let mut dut1_table = Vec::with_capacity(20000);
        for line in text.lines() {
            if line.len() < 68 {
                continue;
            }
            let mjd_str = line[7..15].trim();
            let dut1_str = line[58..68].trim();
            if let (Ok(mjd), Ok(dut1)) = (mjd_str.parse::<f64>(), dut1_str.parse::<f64>()) {
                dut1_table.push((mjd, dut1));
            }
        }
        Self { dut1_table }
    }

    /// Return `TAI - UTC` in seconds for a given MJD (post-1972).
    fn tai_minus_utc(mjd: f64) -> Option<f64> {
        if mjd < LEAP_SECONDS[0].0 {
            return None;
        }
        let idx = LEAP_SECONDS.partition_point(|&(m, _)| m <= mjd);
        Some(LEAP_SECONDS[idx.saturating_sub(1)].1)
    }

    /// Interpolate `DUT1 = UT1 - UTC` from `finals2000A.all` if within table range.
    fn lookup_dut1(&self, mjd: f64) -> Option<f64> {
        let first = self.dut1_table.first()?;
        let last = self.dut1_table.last()?;
        if mjd < first.0 || mjd > last.0 {
            return None;
        }
        let idx = self.dut1_table.partition_point(|&(m, _)| m <= mjd);
        if idx == 0 {
            return Some(first.1);
        }
        if idx >= self.dut1_table.len() {
            return Some(last.1);
        }
        let (m0, d0) = self.dut1_table[idx - 1];
        let (m1, d1) = self.dut1_table[idx];
        // Handle leap-second discontinuity (~1.0s jump) cleanly
        let mut d1_adj = d1;
        if d1 - d0 > 0.5 {
            d1_adj -= 1.0;
        } else if d1 - d0 < -0.5 {
            d1_adj += 1.0;
        }
        let frac = (mjd - m0) / (m1 - m0);
        Some(d0 + frac * (d1_adj - d0))
    }

    /// Compute `Delta T = TT - UT1` in seconds for a given `jd_ut1`.
    pub fn delta_t(&self, jd_ut1: f64) -> f64 {
        let mjd = jd_ut1 - MJD_OFFSET;
        if let (Some(dut1), Some(tai_utc)) = (self.lookup_dut1(mjd), Self::tai_minus_utc(mjd)) {
            return TT_MINUS_TAI + tai_utc - dut1;
        }
        let dec_year = 2000.0 + (jd_ut1 - JD_J2000) / 365.25;
        delta_t_espenak_meeus(dec_year)
    }

    /// Construct a [`Time`] from a Gregorian UT1 date/time (the time scale of nautical almanacs).
    pub fn ut1(&self, year: i32, month: u32, day: u32, hour: u32, minute: u32, second: f64) -> Time {
        let jd_ut1 = gregorian_to_jd(year, month, day, hour, minute, second);
        self.from_jd_ut1(jd_ut1)
    }

    /// Construct a [`Time`] from a Julian Date UT1.
    pub fn from_jd_ut1(&self, jd_ut1: f64) -> Time {
        let delta_t = self.delta_t(jd_ut1);
        let jd_tt = jd_ut1 + delta_t / SECONDS_PER_DAY;
        let jd_tdb = jd_tt + tdb_minus_tt_seconds(jd_tt) / SECONDS_PER_DAY;
        Time {
            jd_ut1,
            jd_tt,
            jd_tdb,
            delta_t,
        }
    }

    /// Construct a [`Time`] from a Gregorian UTC date/time.
    pub fn utc(&self, year: i32, month: u32, day: u32, hour: u32, minute: u32, second: f64) -> Time {
        let jd_utc = gregorian_to_jd(year, month, day, hour, minute, second);
        self.from_jd_utc(jd_utc)
    }

    /// Construct a [`Time`] from a Julian Date UTC.
    pub fn from_jd_utc(&self, jd_utc: f64) -> Time {
        let mjd = jd_utc - MJD_OFFSET;
        if let Some(tai_utc) = Self::tai_minus_utc(mjd) {
            let jd_tt = jd_utc + (TT_MINUS_TAI + tai_utc) / SECONDS_PER_DAY;
            let (jd_ut1, delta_t) = if let Some(dut1) = self.lookup_dut1(mjd) {
                (jd_utc + dut1 / SECONDS_PER_DAY, TT_MINUS_TAI + tai_utc - dut1)
            } else {
                let dt = self.delta_t(jd_utc);
                (jd_tt - dt / SECONDS_PER_DAY, dt)
            };
            let jd_tdb = jd_tt + tdb_minus_tt_seconds(jd_tt) / SECONDS_PER_DAY;
            Time {
                jd_ut1,
                jd_tt,
                jd_tdb,
                delta_t,
            }
        } else {
            // Before 1972 (leap-second era), UTC ≈ UT1
            self.from_jd_ut1(jd_utc)
        }
    }

    /// Construct a [`Time`] from a Julian Date TT.
    pub fn from_jd_tt(&self, jd_tt: f64) -> Time {
        // 3 iterations of fixed-point inversion for UT1 = TT - DeltaT(UT1)
        let mut jd_ut1 = jd_tt - 69.184 / SECONDS_PER_DAY;
        for _ in 0..3 {
            let dt = self.delta_t(jd_ut1);
            jd_ut1 = jd_tt - dt / SECONDS_PER_DAY;
        }
        let delta_t = self.delta_t(jd_ut1);
        let jd_tdb = jd_tt + tdb_minus_tt_seconds(jd_tt) / SECONDS_PER_DAY;
        Time {
            jd_ut1,
            jd_tt,
            jd_tdb,
            delta_t,
        }
    }

    /// Recover Julian Date UTC corresponding to a [`Time`].
    pub fn jd_utc(&self, time: Time) -> f64 {
        let mjd_approx = time.jd_tt - MJD_OFFSET - 69.184 / SECONDS_PER_DAY;
        if let Some(tai_utc) = Self::tai_minus_utc(mjd_approx) {
            time.jd_tt - (TT_MINUS_TAI + tai_utc) / SECONDS_PER_DAY
        } else {
            time.jd_ut1
        }
    }
}

/// An astronomical instant carrying UT1, TT, TDB and sidereal angle helpers.
#[derive(Debug, Clone, Copy)]
pub struct Time {
    pub jd_ut1: f64,
    pub jd_tt: f64,
    pub jd_tdb: f64,
    pub delta_t: f64,
}

impl Time {
    /// Julian centuries of TT since J2000.0.
    #[inline]
    pub fn t_tt(&self) -> f64 {
        (self.jd_tt - JD_J2000) / DAYS_PER_CENTURY
    }

    /// Earth Rotation Angle (IAU 2000, radians) in `[0, 2π)`.
    #[inline]
    pub fn era_rad(&self) -> f64 {
        let tu = self.jd_ut1 - JD_J2000;
        let frac = (0.7790572732640 + 1.00273781191135448 * tu).rem_euclid(1.0);
        frac * TWO_PI
    }

    /// Greenwich Mean Sidereal Time (IAU 2006, SOFA `iauGmst06`, radians) in `[0, 2π)`.
    #[inline]
    pub fn gmst_rad(&self) -> f64 {
        let t = self.t_tt();
        let poly = (0.014506
            + (4612.156534
                + (1.3915817 + (-0.00000044 + (-0.000029956 - 0.0000000368 * t) * t) * t) * t)
                * t)
            * ARCSEC_TO_RAD;
        (self.era_rad() + poly).rem_euclid(TWO_PI)
    }

    /// Greenwich Apparent Sidereal Time (GAST = AHso, radians) in `[0, 2π)`.
    #[inline]
    pub fn gast_rad(&self) -> f64 {
        let t = self.t_tt();
        let (dpsi, _) = nutation_iau2000b(t);
        let epsa = mean_obliquity_iau2006(t);
        let ee = equation_of_equinoxes(t, dpsi, epsa);
        (self.gmst_rad() + ee).rem_euclid(TWO_PI)
    }

    /// Greenwich Apparent Sidereal Time in degrees (`[0, 360)`), i.e., `AHso` (Aries GHA).
    #[inline]
    pub fn gast_deg(&self) -> f64 {
        self.gast_rad() * RAD_TO_DEG
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::path::PathBuf;

    #[test]
    fn test_j2000_epoch() {
        let jd = gregorian_to_jd(2000, 1, 1, 12, 0, 0.0);
        assert_relative_eq!(jd, JD_J2000, epsilon = 1e-12);
    }

    #[test]
    fn test_gast_matches_skyfield_reference() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let finals_path = root.join("data/finals2000A.all");
        if !finals_path.is_file() {
            return;
        }
        let ts = TimeScale::from_finals2000a(&finals_path).unwrap();
        let ref_path = root.join("validation/reference_skyfield.json");
        let ref_json: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(ref_path).unwrap()).unwrap();

        for epoch in ref_json["epochs"].as_array().unwrap() {
            let ut1 = epoch["ut1"].as_array().unwrap();
            let t = ts.ut1(
                ut1[0].as_i64().unwrap() as i32,
                ut1[1].as_u64().unwrap() as u32,
                ut1[2].as_u64().unwrap() as u32,
                ut1[3].as_u64().unwrap() as u32,
                ut1[4].as_u64().unwrap() as u32,
                ut1[5].as_f64().unwrap(),
            );
            let exp_gast = epoch["gast_deg"].as_f64().unwrap();
            let mut diff_deg = (t.gast_deg() - exp_gast).abs();
            if diff_deg > 180.0 {
                diff_deg = 360.0 - diff_deg;
            }
            let diff_arcmin = diff_deg * 60.0;
            // Must agree with Skyfield to well under 0.001' (0.06 arcsec)
            assert!(
                diff_arcmin < 0.001,
                "GAST mismatch for {:?}: got={}, exp={}, diff={diff_arcmin:.6}'",
                ut1,
                t.gast_deg(),
                exp_gast
            );
        }
    }
}
