//! Astronomical time scales (JD, TT, TDB, UTC, UT1 via `finals2000A.all`, ERA, GAST).

/// Julian Date of J2000.0 epoch (2000-01-01 12:00:00 TT).
pub const JD_J2000: f64 = 2451545.0;

/// Seconds per Julian day.
pub const SECONDS_PER_DAY: f64 = 86400.0;

/// Convert a proleptic Gregorian calendar date (year, month, day, hour, minute, second) to Julian Date.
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

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_j2000_epoch() {
        let jd = gregorian_to_jd(2000, 1, 1, 12, 0, 0.0);
        assert_relative_eq!(jd, JD_J2000, epsilon = 1e-12);
    }
}
