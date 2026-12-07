//! Generic astronomical event search: threshold crossings (rise/set/twilight/prayer angles),
//! local extrema (meridian culmination/nadir), Moon phases (NL/PQ/PL/DQ), and Seasons
//! (equinoxes and solstices).

use crate::astrometry::GeocentricContext;
use crate::frames::{
    DEG_TO_RAD, RAD_TO_DEG, TWO_PI, icrs_to_true_of_date, mul_vec, rot_x,
};
use crate::spk::{SpkKernel, naif};
use crate::time::{Time, TimeScale, gregorian_to_jd};
use crate::Result;

/// Default bisection tolerance in days (~0.5 seconds, matching `ephemerides_calcul.py`).
pub const DEFAULT_EPSILON_DAYS: f64 = 0.5 / 86400.0;

/// Find all rising and setting threshold crossings of `f(jd) - threshold` in `[jd0, jd1]`.
/// Returns `(risings, settings)` as Julian Dates.
pub fn find_crossings<F>(
    jd0: f64,
    jd1: f64,
    step_days: f64,
    epsilon_days: f64,
    threshold: f64,
    mut f: F,
) -> Result<(Vec<f64>, Vec<f64>)>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut risings = Vec::new();
    let mut settings = Vec::new();
    if jd1 <= jd0 || step_days <= 0.0 {
        return Ok((risings, settings));
    }

    let n_steps = ((jd1 - jd0) / step_days).ceil().max(1.0) as usize;
    let dt = (jd1 - jd0) / (n_steps as f64);

    let mut t_prev = jd0;
    let mut above_prev = f(t_prev)? > threshold;

    for i in 1..=n_steps {
        let t_curr = if i == n_steps { jd1 } else { jd0 + (i as f64) * dt };
        let above_curr = f(t_curr)? > threshold;

        if above_curr != above_prev {
            let mut lo = t_prev;
            let mut hi = t_curr;
            let lo_above = above_prev;
            while (hi - lo) > epsilon_days {
                let mid = 0.5 * (lo + hi);
                let mid_above = f(mid)? > threshold;
                if mid_above == lo_above {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let root = 0.5 * (lo + hi);
            if above_curr {
                risings.push(root);
            } else {
                settings.push(root);
            }
        }
        t_prev = t_curr;
        above_prev = above_curr;
    }

    Ok((risings, settings))
}

/// Find local maxima `(jd, value)` of `f(jd)` in `[jd0, jd1]` using stepping + golden-section search.
pub fn find_maxima<F>(
    jd0: f64,
    jd1: f64,
    step_days: f64,
    epsilon_days: f64,
    mut f: F,
) -> Result<Vec<(f64, f64)>>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut maxima = Vec::new();
    if jd1 <= jd0 || step_days <= 0.0 {
        return Ok(maxima);
    }

    let n_steps = ((jd1 - jd0) / step_days).ceil().max(2.0) as usize;
    let dt = (jd1 - jd0) / (n_steps as f64);

    let mut ts = Vec::with_capacity(n_steps + 1);
    let mut ys = Vec::with_capacity(n_steps + 1);
    for i in 0..=n_steps {
        let t = if i == n_steps { jd1 } else { jd0 + (i as f64) * dt };
        ts.push(t);
        ys.push(f(t)?);
    }

    const INV_PHI: f64 = 0.618_033_988_749_894_9;

    for i in 1..n_steps {
        if ys[i] >= ys[i - 1] && ys[i] >= ys[i + 1] && (ys[i] > ys[i - 1] || ys[i] > ys[i + 1]) {
            let mut a = ts[i - 1];
            let mut b = ts[i + 1];
            let mut c = b - INV_PHI * (b - a);
            let mut d = a + INV_PHI * (b - a);
            let mut fc = f(c)?;
            let mut fd = f(d)?;

            while (b - a) > epsilon_days {
                if fc < fd {
                    a = c;
                    c = d;
                    fc = fd;
                    d = a + INV_PHI * (b - a);
                    fd = f(d)?;
                } else {
                    b = d;
                    d = c;
                    fd = fc;
                    c = b - INV_PHI * (b - a);
                    fc = f(c)?;
                }
            }
            let t_best = 0.5 * (a + b);
            let y_best = f(t_best)?;
            maxima.push((t_best, y_best));
        }
    }

    Ok(maxima)
}

/// Find local minima `(jd, value)` of `f(jd)` in `[jd0, jd1]`.
pub fn find_minima<F>(
    jd0: f64,
    jd1: f64,
    step_days: f64,
    epsilon_days: f64,
    mut f: F,
) -> Result<Vec<(f64, f64)>>
where
    F: FnMut(f64) -> Result<f64>,
{
    let res = find_maxima(jd0, jd1, step_days, epsilon_days, |t| Ok(-f(t)?))?;
    Ok(res.into_iter().map(|(t, y)| (t, -y)).collect())
}

/// Apparent geocentric true-of-date ecliptic longitude of `target` in degrees `[0, 360)`.
pub fn apparent_ecliptic_lon_deg(spk: &SpkKernel, time: Time, target: i32) -> Result<f64> {
    let ctx = GeocentricContext::at(spk, time)?;
    let app = ctx.observe_body(spk, target)?;
    let (_, _, deps, epsa) = icrs_to_true_of_date(time.t_tt());
    let true_eps = epsa + deps;

    let ra = app.ra_deg * DEG_TO_RAD;
    let dec = app.dec_deg * DEG_TO_RAD;
    let (s_dec, c_dec) = dec.sin_cos();
    let (s_ra, c_ra) = ra.sin_cos();
    let v_eq = [c_dec * c_ra, c_dec * s_ra, s_dec];
    // Equatorial -> Ecliptic: rotate around X by +true_eps
    let v_ecl = mul_vec(&rot_x(true_eps), v_eq);
    Ok(v_ecl[1].atan2(v_ecl[0]).rem_euclid(TWO_PI) * RAD_TO_DEG)
}

/// Principal Moon phases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MoonPhase {
    NewMoon = 0,
    FirstQuarter = 1,
    FullMoon = 2,
    LastQuarter = 3,
}

impl MoonPhase {
    pub fn from_quarter(q: u8) -> Self {
        match q % 4 {
            0 => Self::NewMoon,
            1 => Self::FirstQuarter,
            2 => Self::FullMoon,
            _ => Self::LastQuarter,
        }
    }
}

/// Find all principal Moon phases in `[jd_tt_start, jd_tt_end]`.
/// Returns `Vec<(jd_tt, MoonPhase)>` accurate to `epsilon_days` (~0.5 s).
pub fn find_moon_phases(
    spk: &SpkKernel,
    ts: &TimeScale,
    jd_tt_start: f64,
    jd_tt_end: f64,
) -> Result<Vec<(f64, MoonPhase)>> {
    let phase_quarter = |jd_tt: f64| -> Result<u8> {
        let t = ts.from_jd_tt(jd_tt);
        let lon_m = apparent_ecliptic_lon_deg(spk, t, naif::MOON)?;
        let lon_s = apparent_ecliptic_lon_deg(spk, t, naif::SUN)?;
        let diff = (lon_m - lon_s).rem_euclid(360.0);
        Ok(((diff / 90.0).floor() as u8) % 4)
    };

    let step = 1.0; // Moon quarters are ~7.4 days apart
    let n_steps = ((jd_tt_end - jd_tt_start) / step).ceil().max(1.0) as usize;
    let dt = (jd_tt_end - jd_tt_start) / (n_steps as f64);

    let mut out = Vec::new();
    let mut t_prev = jd_tt_start;
    let mut q_prev = phase_quarter(t_prev)?;

    for i in 1..=n_steps {
        let t_curr = if i == n_steps {
            jd_tt_end
        } else {
            jd_tt_start + (i as f64) * dt
        };
        let q_curr = phase_quarter(t_curr)?;
        if q_curr != q_prev {
            let mut lo = t_prev;
            let mut hi = t_curr;
            let q_lo = q_prev;
            while (hi - lo) > DEFAULT_EPSILON_DAYS {
                let mid = 0.5 * (lo + hi);
                let q_mid = phase_quarter(mid)?;
                if q_mid == q_lo {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push((0.5 * (lo + hi), MoonPhase::from_quarter(q_curr)));
        }
        t_prev = t_curr;
        q_prev = q_curr;
    }

    Ok(out)
}

/// Astronomical seasons (Northern Hemisphere naming).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Season {
    SpringEquinox = 0,
    SummerSolstice = 1,
    AutumnEquinox = 2,
    WinterSolstice = 3,
}

impl Season {
    pub fn from_quarter(q: u8) -> Self {
        match q % 4 {
            0 => Self::SpringEquinox,
            1 => Self::SummerSolstice,
            2 => Self::AutumnEquinox,
            _ => Self::WinterSolstice,
        }
    }
}

/// Find the 4 astronomical seasons (equinoxes and solstices) for Gregorian `year`.
/// Returns `Vec<(jd_tt, Season)>`.
pub fn find_seasons(spk: &SpkKernel, ts: &TimeScale, year: i32) -> Result<Vec<(f64, Season)>> {
    let jd_start = gregorian_to_jd(year, 1, 1, 0, 0, 0.0);
    let jd_end = gregorian_to_jd(year + 1, 1, 1, 0, 0, 0.0);

    let season_q = |jd_tt: f64| -> Result<u8> {
        let t = ts.from_jd_tt(jd_tt);
        let lon_s = apparent_ecliptic_lon_deg(spk, t, naif::SUN)?;
        Ok(((lon_s / 90.0).floor() as u8) % 4)
    };

    let step = 10.0; // Seasons are ~90 days apart
    let n_steps = ((jd_end - jd_start) / step).ceil().max(1.0) as usize;
    let dt = (jd_end - jd_start) / (n_steps as f64);

    let mut out = Vec::new();
    let mut t_prev = jd_start;
    let mut q_prev = season_q(t_prev)?;

    for i in 1..=n_steps {
        let t_curr = if i == n_steps {
            jd_end
        } else {
            jd_start + (i as f64) * dt
        };
        let q_curr = season_q(t_curr)?;
        if q_curr != q_prev {
            let mut lo = t_prev;
            let mut hi = t_curr;
            let q_lo = q_prev;
            while (hi - lo) > DEFAULT_EPSILON_DAYS {
                let mid = 0.5 * (lo + hi);
                let q_mid = season_q(mid)?;
                if q_mid == q_lo {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push((0.5 * (lo + hi), Season::from_quarter(q_curr)));
        }
        t_prev = t_curr;
        q_prev = q_curr;
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::jd_to_gregorian;
    use std::path::PathBuf;

    fn load_test_data() -> (SpkKernel, TimeScale) {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let spk = SpkKernel::open(root.join("data/de440s.bsp")).expect("de440s.bsp");
        let ts = TimeScale::from_finals2000a(root.join("data/finals2000A.all")).expect("finals2000A.all");
        (spk, ts)
    }

    #[test]
    fn test_seasons_2027_matches_skyfield() {
        let (spk, ts) = load_test_data();
        let seasons = find_seasons(&spk, &ts, 2027).unwrap();
        assert_eq!(seasons.len(), 4);
        // Python Skyfield reference UTC:
        // 0: 2027-03-20T20:24:41Z
        // 1: 2027-06-21T14:10:50Z
        // 2: 2027-09-23T06:01:43Z
        // 3: 2027-12-22T02:42:10Z
        let expected = [
            (Season::SpringEquinox, gregorian_to_jd(2027, 3, 20, 20, 24, 41.0)),
            (Season::SummerSolstice, gregorian_to_jd(2027, 6, 21, 14, 10, 50.0)),
            (Season::AutumnEquinox, gregorian_to_jd(2027, 9, 23, 6, 1, 43.0)),
            (Season::WinterSolstice, gregorian_to_jd(2027, 12, 22, 2, 42, 10.0)),
        ];
        for ((jd_tt, season), (exp_s, exp_jd_utc)) in seasons.into_iter().zip(expected) {
            assert_eq!(season, exp_s);
            let jd_utc = ts.jd_utc(ts.from_jd_tt(jd_tt));
            let diff_sec = (jd_utc - exp_jd_utc).abs() * 86400.0;
            let g = jd_to_gregorian(jd_utc);
            assert!(diff_sec < 2.0, "Season {:?} diff = {:.2}s ({:?})", season, diff_sec, g);
        }
    }

    #[test]
    fn test_moon_phases_jan_2027_matches_skyfield() {
        let (spk, ts) = load_test_data();
        let jd0 = ts.utc(2027, 1, 1, 0, 0, 0.0).jd_tt;
        let jd1 = ts.utc(2027, 2, 1, 0, 0, 0.0).jd_tt;
        let phases = find_moon_phases(&spk, &ts, jd0, jd1).unwrap();
        assert_eq!(phases.len(), 4);
        let expected = [
            (MoonPhase::NewMoon, gregorian_to_jd(2027, 1, 7, 20, 24, 23.0)),
            (MoonPhase::FirstQuarter, gregorian_to_jd(2027, 1, 15, 20, 34, 31.0)),
            (MoonPhase::FullMoon, gregorian_to_jd(2027, 1, 22, 12, 17, 23.0)),
            (MoonPhase::LastQuarter, gregorian_to_jd(2027, 1, 29, 10, 55, 28.0)),
        ];
        for ((jd_tt, ph), (exp_p, exp_jd_utc)) in phases.into_iter().zip(expected) {
            assert_eq!(ph, exp_p);
            let jd_utc = ts.jd_utc(ts.from_jd_tt(jd_tt));
            let diff_sec = (jd_utc - exp_jd_utc).abs() * 86400.0;
            assert!(diff_sec < 2.0, "Phase {:?} diff = {:.2}s", ph, diff_sec);
        }
    }
}

