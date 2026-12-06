//! Rise, set, civil twilight, azimuth, lunar age, and planetary visual magnitudes
//! matching the French Nautical Almanac (SHOM / Bureau des longitudes) conventions.

use crate::almanac::DailyEphemeris;
use crate::astrometry::{AU_KM, GeocentricContext};
use crate::frames::{DEG_TO_RAD, RAD_TO_DEG, dot, norm, sub};
use crate::spk::{SpkKernel, naif};
use crate::time::TimeScale;
use crate::Result;
use serde::{Deserialize, Serialize};

/// The 28 official latitudes of the French Nautical Almanac (70°N to 56°S).
pub const LATITUDES_TABLE: [f64; 28] = [
    70.0, 68.0, 66.0, 64.0, 62.0, 60.0, 58.0, 56.0, 54.0, 52.0, 50.0, 45.0, 40.0, 35.0, 30.0,
    20.0, 10.0, 0.0, -10.0, -20.0, -30.0, -35.0, -40.0, -45.0, -50.0, -52.0, -54.0, -56.0,
];

/// Official printed labels for the 28 latitudes.
pub const LATITUDES_LABELS: [&str; 28] = [
    "70 N", "68", "66", "64", "62 N", "60 N", "58", "56", "54", "52 N", "50 N", "45", "40", "35",
    "30 N", "20 N", "10 N", "0", "10 S", "20 S", "30 S", "35", "40", "45", "50 S", "52 S", "54",
    "56 S",
];

/// Solar & lunar rise/set/twilight phenomena for a single latitude.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LatitudePhenomena {
    pub lat_deg: f64,
    pub label: String,
    pub sun_dawn: String,
    pub sun_rise: String,
    pub sun_rise_z: String,
    pub sun_set: String,
    pub sun_set_z: String,
    pub sun_dusk: String,
    pub moon_rise_min: Option<f64>,
    pub moon_set_min: Option<f64>,
    pub moon_rise: String,
    pub moon_rise_var: String,
    pub moon_set: String,
    pub moon_set_var: String,
}

/// Planetary daily footer summary (v, d, visual magnitude, horizontal parallax).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PlanetSummary {
    pub v_arcmin: f64,
    pub d_arcmin: f64,
    pub mag: f64,
    pub hp_arcmin: f64,
}

/// Complete daily phenomena + summaries for a nautical almanac page.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DailyPhenomena {
    pub sun_d_arcmin: f64,
    pub moon_age_days: f64,
    /// Principal lunar phase occurring on this UT1 day: `"NL"`, `"PQ"`, `"PL"`, `"DQ"`, or `""`.
    pub moon_phase: String,
    pub venus: PlanetSummary,
    pub mars: PlanetSummary,
    pub jupiter: PlanetSummary,
    pub saturn: PlanetSummary,
    pub latitudes: Vec<LatitudePhenomena>,
}

/// Format minutes since 00h UT1 as `H MM` (e.g. `9 50`, `24 22`). `23h 59.6m` -> `24 00`.
pub fn format_hm(minutes: f64) -> String {
    let total = minutes.round() as i32;
    let hh = total / 60;
    let mm = total % 60;
    format!("{hh} {mm:02}")
}

/// Format lunar `Var p. 10°G` (unsigned, French comma) or `—`.
pub fn format_var_10g(m_today: Option<f64>, m_tomorrow: Option<f64>) -> String {
    let (Some(t0), Some(t1)) = (m_today, m_tomorrow) else {
        return "—".into();
    };
    if t1 >= 1440.0 || t0 >= 1440.0 {
        return "—".into();
    }
    let diff = ((t1 - t0 + 720.0).rem_euclid(1440.0)) - 720.0;
    format!("{:.1}", diff.abs() / 36.0).replace('.', ",")
}

/// Interpolate `(gha_deg, dec_deg, hp_arcmin)` linearly at fractional hour `h` in `[0, 24]`.
fn interp_body(rows: &[(f64, f64, f64)], h: f64) -> (f64, f64, f64) {
    let h_clamped = h.clamp(0.0, (rows.len() - 1) as f64);
    let i0 = (h_clamped.floor() as usize).min(rows.len() - 2);
    let f = h_clamped - i0 as f64;
    let (g0, d0, p0) = rows[i0];
    let (g1, d1, p1) = rows[i0 + 1];
    let mut dg = g1 - g0;
    if dg < -180.0 {
        dg += 360.0;
    } else if dg > 180.0 {
        dg -= 360.0;
    }
    let g = (g0 + f * dg).rem_euclid(360.0);
    let d = d0 + f * (d1 - d0);
    let p = p0 + f * (p1 - p0);
    (g, d, p)
}

/// Geometric altitude (degrees) minus target threshold `h0_deg` at Greenwich (`lon = 0`).
#[inline]
fn alt_diff(lat_rad: f64, gha_deg: f64, dec_deg: f64, h0_deg: f64) -> f64 {
    let dec_rad = dec_deg * DEG_TO_RAD;
    let gha_rad = gha_deg * DEG_TO_RAD;
    let sin_h = lat_rad.sin() * dec_rad.sin() + lat_rad.cos() * dec_rad.cos() * gha_rad.cos();
    sin_h.clamp(-1.0, 1.0).asin() * RAD_TO_DEG - h0_deg
}

/// Compute azimuth `Z` in `[0, 360)` at rise (`is_rise = true`) or set (`is_rise = false`).
fn azimuth_deg(lat_rad: f64, dec_deg: f64, h0_deg: f64, is_rise: bool) -> i32 {
    let dec_rad = dec_deg * DEG_TO_RAD;
    let h0_rad = h0_deg * DEG_TO_RAD;
    let denom = lat_rad.cos() * h0_rad.cos();
    let cos_z = if denom.abs() < 1e-12 {
        0.0
    } else {
        ((dec_rad.sin() - lat_rad.sin() * h0_rad.sin()) / denom).clamp(-1.0, 1.0)
    };
    let z = cos_z.acos() * RAD_TO_DEG;
    let z_full = if is_rise { z } else { 360.0 - z };
    z_full.round() as i32
}

/// Find first rising (`rising = true`) or setting (`rising = false`) crossing in `[0, max_hours]`.
fn find_crossing(
    rows: &[(f64, f64, f64)],
    lat_rad: f64,
    threshold_fn: impl Fn(f64) -> f64,
    rising: bool,
    max_hours: f64,
) -> Option<(f64, f64)> {
    let step = 0.25; // 15-minute scan grid
    let steps = (max_hours / step).round() as usize;

    let eval = |h: f64| -> (f64, f64) {
        let (g, d, p) = interp_body(rows, h);
        (alt_diff(lat_rad, g, d, threshold_fn(p)), d)
    };

    let (mut prev_val, _) = eval(0.0);
    for k in 1..=steps {
        let h1 = (k as f64) * step;
        let (val, _) = eval(h1);
        let crossed = if rising {
            prev_val < 0.0 && val >= 0.0
        } else {
            prev_val >= 0.0 && val < 0.0
        };
        if crossed {
            // Bisect to < 0.5 second accuracy
            let mut lo = h1 - step;
            let mut hi = h1;
            let mut vlo = prev_val;
            for _ in 0..16 {
                let mid = 0.5 * (lo + hi);
                let (vmid, _) = eval(mid);
                let same_sign = (vlo < 0.0) == (vmid < 0.0);
                if same_sign {
                    lo = mid;
                    vlo = vmid;
                } else {
                    hi = mid;
                }
            }
            let h_exact = 0.5 * (lo + hi);
            let (_, dec_at) = eval(h_exact);
            return Some((h_exact * 60.0, dec_at));
        }
        prev_val = val;
    }
    None
}

/// Compute visual magnitude of Venus, Mars, Jupiter, or Saturn at `jd_tdb` (Mallama & Hilton 2018 / Meeus).
pub fn planet_magnitude(spk: &SpkKernel, target: i32, jd_tdb: f64) -> Result<f64> {
    let p_earth = spk.barycentric_state(naif::EARTH, jd_tdb)?.pos_km;
    let p_sun = spk.barycentric_state(naif::SUN, jd_tdb)?.pos_km;
    let p_tgt = spk.barycentric_state(target, jd_tdb)?.pos_km;

    let v_helio = sub(p_tgt, p_sun);
    let v_geo = sub(p_tgt, p_earth);
    let r = norm(v_helio) / AU_KM;
    let delta = norm(v_geo) / AU_KM;

    // Phase angle i (degrees) between Sun and Earth as seen from planet
    let cos_i = (dot(v_helio, v_geo) / (norm(v_helio) * norm(v_geo))).clamp(-1.0, 1.0);
    let i_deg = cos_i.acos() * RAD_TO_DEG;

    let dist_term = 5.0 * (r * delta).log10();
    let mag = match target {
        naif::VENUS => {
            if i_deg < 163.7 {
                -4.384 + dist_term - 1.044e-3 * i_deg + 3.687e-4 * i_deg.powi(2)
                    - 2.814e-6 * i_deg.powi(3)
                    + 8.938e-9 * i_deg.powi(4)
            } else {
                236.05828 + dist_term - 2.81914 * i_deg + 8.39034e-3 * i_deg.powi(2)
            }
        }
        naif::MARS_BARYCENTER => -1.56 + dist_term + 0.016 * i_deg,
        naif::JUPITER_BARYCENTER => -9.42 + dist_term + 0.005 * i_deg,
        naif::SATURN_BARYCENTER => {
            // Saturn with ring tilt B (Meeus ch. 45 simplified pole J2000: RA=40.589°, Dec=83.537°)
            let pole_ra = 40.589 * DEG_TO_RAD;
            let pole_dec = 83.537 * DEG_TO_RAD;
            let pole = [
                pole_dec.cos() * pole_ra.cos(),
                pole_dec.cos() * pole_ra.sin(),
                pole_dec.sin(),
            ];
            let sin_b = (dot(v_geo, pole) / norm(v_geo)).abs().clamp(0.0, 1.0);
            -8.88 + dist_term + 0.044 * i_deg - 2.60 * sin_b + 1.25 * sin_b * sin_b
        }
        _ => 0.0,
    };
    Ok(mag)
}

/// Compute lunar age in days since the previous New Moon (exact ecliptic longitude conjunction).
pub fn moon_age_days(spk: &SpkKernel, ts: &TimeScale, jd_ut1: f64) -> Result<f64> {
    let ecl_lon_deg = |ra_deg: f64, dec_deg: f64, eps_rad: f64| -> f64 {
        let ra = ra_deg * DEG_TO_RAD;
        let dec = dec_deg * DEG_TO_RAD;
        let y = ra.sin() * eps_rad.cos() + dec.tan() * eps_rad.sin();
        let x = ra.cos();
        (y.atan2(x) * RAD_TO_DEG).rem_euclid(360.0)
    };

    let elong = |jd: f64| -> Result<f64> {
        let t = ts.from_jd_ut1(jd);
        let eps = crate::frames::mean_obliquity_iau2006(t.t_tt());
        let ctx = GeocentricContext::at(spk, t)?;
        let sun = ctx.observe_body(spk, naif::SUN)?;
        let moon = ctx.observe_body(spk, naif::MOON)?;
        let lon_s = ecl_lon_deg(sun.ra_deg, sun.dec_deg, eps);
        let lon_m = ecl_lon_deg(moon.ra_deg, moon.dec_deg, eps);
        let mut diff = (lon_m - lon_s).rem_euclid(360.0);
        if diff > 180.0 {
            diff -= 360.0;
        }
        Ok(diff)
    };

    // Initial estimate of days since New Moon
    let e0 = elong(jd_ut1)?;
    let e0_pos = e0.rem_euclid(360.0);
    let mut est_jd = jd_ut1 - (e0_pos / 360.0) * 29.530589;

    // 4 secant/Newton steps (Moon moves ~12.19°/day relative to Sun)
    for _ in 0..5 {
        let e = elong(est_jd)?;
        if e.abs() < 0.01 {
            break;
        }
        est_jd -= e / 12.19075;
    }

    let mut age = jd_ut1 - est_jd;
    if age < 0.0 {
        age += 29.530589;
    }
    Ok(age)
}

/// Compute complete daily phenomena (28 latitudes + planet summaries + Moon age)
/// from `today` and `tomorrow` (used for lunar `Var p. 10°G` and after-midnight crossings).
pub fn compute_daily_phenomena(
    spk: &SpkKernel,
    ts: &TimeScale,
    today: &DailyEphemeris,
    tomorrow: Option<&DailyEphemeris>,
) -> Result<DailyPhenomena> {
    let sun_rows: Vec<(f64, f64, f64)> = today
        .rows
        .iter()
        .map(|r| (r.sun.gha_deg, r.sun.dec_deg, 0.0))
        .collect();

    // Extend Moon rows to 26h using tomorrow's 01h & 02h if available
    let mut moon_rows: Vec<(f64, f64, f64)> = today
        .rows
        .iter()
        .map(|r| (r.moon.gha_deg, r.moon.dec_deg, r.moon.hp_arcmin))
        .collect();
    if let Some(tom) = tomorrow {
        for h in 1..=2 {
            let r = &tom.rows[h];
            moon_rows.push((r.moon.gha_deg, r.moon.dec_deg, r.moon.hp_arcmin));
        }
    }

    let moon_rows_tom: Option<Vec<(f64, f64, f64)>> = tomorrow.map(|tom| {
        tom.rows
            .iter()
            .map(|r| (r.moon.gha_deg, r.moon.dec_deg, r.moon.hp_arcmin))
            .collect()
    });

    // Sun upper limb horizon threshold: -(34' + SD - 8.8")
    let sun_h0_deg = -(34.0 + today.sun_sd_arcmin - 8.8 / 60.0) / 60.0;
    let civil_twilight_deg = -6.0;

    let mut latitudes = Vec::with_capacity(28);
    for (idx, &lat_deg) in LATITUDES_TABLE.iter().enumerate() {
        let lat_rad = lat_deg * DEG_TO_RAD;

        let sun_dawn_ev = find_crossing(&sun_rows, lat_rad, |_| civil_twilight_deg, true, 24.0);
        let sun_rise_ev = find_crossing(&sun_rows, lat_rad, |_| sun_h0_deg, true, 24.0);
        let sun_set_ev = find_crossing(&sun_rows, lat_rad, |_| sun_h0_deg, false, 24.0);
        let sun_dusk_ev = find_crossing(&sun_rows, lat_rad, |_| civil_twilight_deg, false, 24.0);

        // Noon altitude to distinguish polar night (S.S.H.) vs midnight sun (S.A.H.)
        let sun_noon_alt = alt_diff(lat_rad, sun_rows[12].0, sun_rows[12].1, sun_h0_deg);
        let sun_mid_alt = alt_diff(lat_rad, sun_rows[0].0, sun_rows[0].1, civil_twilight_deg);

        let (sun_rise, sun_rise_z) = match sun_rise_ev {
            Some((m, dec)) => (
                format_hm(m),
                format!("{}", azimuth_deg(lat_rad, dec, sun_h0_deg, true)),
            ),
            None => (
                if sun_noon_alt > 0.0 { "S.A.H." } else { "S.S.H." }.into(),
                "—".into(),
            ),
        };

        let (sun_set, sun_set_z) = match sun_set_ev {
            Some((m, dec)) => (
                format_hm(m),
                format!("{}", azimuth_deg(lat_rad, dec, sun_h0_deg, false)),
            ),
            None => (
                if sun_noon_alt > 0.0 { "S.A.H." } else { "S.S.H." }.into(),
                "—".into(),
            ),
        };

        let sun_dawn = match sun_dawn_ev {
            Some((m, _)) => format_hm(m),
            None => if sun_mid_alt > 0.0 { "C.T.N." } else { "S.S.H." }.into(),
        };
        let sun_dusk = match sun_dusk_ev {
            Some((m, _)) => format_hm(m),
            None => if sun_mid_alt > 0.0 { "C.T.N." } else { "S.S.H." }.into(),
        };

        // Moon upper limb threshold: h0 = 0.7275 * pi - 34' (degrees)
        let moon_thresh = |hp_arcmin: f64| (0.7275 * hp_arcmin - 34.0) / 60.0;
        let max_moon_h = (moon_rows.len() - 1) as f64;
        let moon_rise_ev = find_crossing(&moon_rows, lat_rad, moon_thresh, true, max_moon_h);
        let moon_set_ev = find_crossing(&moon_rows, lat_rad, moon_thresh, false, max_moon_h);

        let moon_rise_min = moon_rise_ev.map(|(m, _)| m);
        let moon_set_min = moon_set_ev.map(|(m, _)| m);

        let moon_rise_tom = moon_rows_tom
            .as_ref()
            .and_then(|r| find_crossing(r, lat_rad, moon_thresh, true, 24.0))
            .map(|(m, _)| m);
        let moon_set_tom = moon_rows_tom
            .as_ref()
            .and_then(|r| find_crossing(r, lat_rad, moon_thresh, false, 24.0))
            .map(|(m, _)| m);

        let moon_alt_12 = alt_diff(
            lat_rad,
            moon_rows[12].0,
            moon_rows[12].1,
            moon_thresh(moon_rows[12].2),
        );

        let moon_rise = match moon_rise_min {
            Some(m) => format_hm(m),
            None => if moon_alt_12 > 0.0 { "L.A.H." } else { "L.S.H." }.into(),
        };
        let moon_set = match moon_set_min {
            Some(m) => format_hm(m),
            None => if moon_alt_12 > 0.0 { "L.A.H." } else { "L.S.H." }.into(),
        };

        latitudes.push(LatitudePhenomena {
            lat_deg,
            label: LATITUDES_LABELS[idx].into(),
            sun_dawn,
            sun_rise,
            sun_rise_z,
            sun_set,
            sun_set_z,
            sun_dusk,
            moon_rise_min,
            moon_set_min,
            moon_rise,
            moon_rise_var: format_var_10g(moon_rise_min, moon_rise_tom),
            moon_set,
            moon_set_var: format_var_10g(moon_set_min, moon_set_tom),
        });
    }

    // Sun hourly declination variation d (arcmin)
    let sun_d_arcmin = ((today.rows[24].sun.dec_deg - today.rows[0].sun.dec_deg).abs() * 60.0) / 24.0;

    // Moon age at 00h UT1 + principal phase (NL/PQ/PL/DQ) occurring during [00h..24h] UT1
    let age = moon_age_days(spk, ts, today.jd_ut1_0h)?;
    let ecl_elong_deg = |row: &crate::almanac::HourlyRow, jd: f64| -> f64 {
        let t = ts.from_jd_ut1(jd);
        let eps = crate::frames::mean_obliquity_iau2006(t.t_tt());
        let to_lon = |ra_d: f64, dec_d: f64| -> f64 {
            let ra = ra_d * DEG_TO_RAD;
            let dec = dec_d * DEG_TO_RAD;
            ((ra.sin() * eps.cos() + dec.tan() * eps.sin()).atan2(ra.cos()) * RAD_TO_DEG)
                .rem_euclid(360.0)
        };
        let ls = to_lon(row.sun.ra_deg, row.sun.dec_deg);
        let lm = to_lon(row.moon.ra_deg, row.moon.dec_deg);
        (lm - ls).rem_euclid(360.0)
    };
    let e0 = ecl_elong_deg(&today.rows[0], today.jd_ut1_0h);
    let e24 = ecl_elong_deg(&today.rows[24], today.jd_ut1_0h + 1.0);
    let moon_phase = if e0 > 340.0 && e24 < 20.0 {
        "NL"
    } else if e0 < 90.0 && e24 >= 90.0 {
        "PQ"
    } else if e0 < 180.0 && e24 >= 180.0 {
        "PL"
    } else if e0 < 270.0 && e24 >= 270.0 {
        "DQ"
    } else {
        ""
    }
    .to_string();

    // Planet summaries at 00h UT1
    let jd_tdb_0h = ts.from_jd_ut1(today.jd_ut1_0h).jd_tdb;
    let make_planet = |target: i32,
                       p0: &crate::astrometry::ApparentPosition,
                       p24: &crate::astrometry::ApparentPosition|
     -> Result<PlanetSummary> {
        // Mean hourly GHA rate minus 15° (signed -> unsigned like official book)
        let mut d_gha = p24.gha_deg - p0.gha_deg;
        if d_gha < -180.0 {
            d_gha += 360.0;
        } else if d_gha > 180.0 {
            d_gha -= 360.0;
        }
        // In 24h, planet GHA advances by 360° + d_gha -> hourly rate minus 15° is d_gha / 24
        let v_arcmin = (d_gha * 60.0 / 24.0).abs();
        let d_arcmin = ((p24.dec_deg - p0.dec_deg).abs() * 60.0) / 24.0;
        let mag = planet_magnitude(spk, target, jd_tdb_0h)?;
        Ok(PlanetSummary {
            v_arcmin,
            d_arcmin,
            mag,
            hp_arcmin: p0.hp_arcmin,
        })
    };

    Ok(DailyPhenomena {
        sun_d_arcmin,
        moon_age_days: age,
        moon_phase,
        venus: make_planet(naif::VENUS, &today.rows[0].venus, &today.rows[24].venus)?,
        mars: make_planet(naif::MARS_BARYCENTER, &today.rows[0].mars, &today.rows[24].mars)?,
        jupiter: make_planet(naif::JUPITER_BARYCENTER, &today.rows[0].jupiter, &today.rows[24].jupiter)?,
        saturn: make_planet(naif::SATURN_BARYCENTER, &today.rows[0].saturn, &today.rows[24].saturn)?,
        latitudes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::almanac::EphemerisEngine;
    use std::path::PathBuf;

    #[test]
    fn test_phenomena_jan_1_2027_matches_official_page() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let bsp = root.join("data/de440s.bsp");
        let finals = root.join("data/finals2000A.all");
        if !bsp.is_file() || !finals.is_file() {
            return;
        }
        let engine = EphemerisEngine::load(&bsp, &finals).unwrap();
        let day1 = engine.compute_day(2027, 1, 1).unwrap();
        let day2 = engine.compute_day(2027, 1, 2).unwrap();
        let phen = compute_daily_phenomena(&engine.spk, &engine.ts, &day1, Some(&day2)).unwrap();

        // Reference values from official page "VENDREDI 1 JANVIER 2027":
        // 70 N: dawn 9 50, rise S.S.H., Z —, moon rise 3 55, moon set 9 33
        assert_eq!(phen.latitudes[0].sun_rise, "S.S.H.");
        assert_eq!(phen.latitudes[0].sun_dawn, "9 50");
        // 50 N (index 10): dawn 7 20, rise 7 58, Z 126
        assert_eq!(phen.latitudes[10].label, "50 N");
        assert_eq!(phen.latitudes[10].sun_rise, "7 58");
        assert_eq!(phen.latitudes[10].sun_rise_z, "126");
        // 0° (index 17): dawn 5 37, rise 6 00, Z 113
        assert_eq!(phen.latitudes[17].label, "0");
        assert_eq!(phen.latitudes[17].sun_rise, "6 00");
        assert_eq!(phen.latitudes[17].sun_rise_z, "113");
        // Sun d = 0.21', Moon Age ≈ 23.0j
        assert!((phen.sun_d_arcmin - 0.21).abs() < 0.02, "sun_d={}", phen.sun_d_arcmin);
        assert!((phen.moon_age_days - 23.0).abs() < 0.2, "age={}", phen.moon_age_days);
        // Planet magnitudes: Venus ~ -4.5, Mars ~ -0.2, Jupiter ~ -2.4, Saturn ~ +0.8
        assert!((phen.venus.mag - (-4.5)).abs() < 0.2, "venus mag={}", phen.venus.mag);
        assert!((phen.mars.mag - (-0.2)).abs() < 0.2, "mars mag={}", phen.mars.mag);
        assert!((phen.jupiter.mag - (-2.4)).abs() < 0.2, "jupiter mag={}", phen.jupiter.mag);
        assert!((phen.saturn.mag - 0.8).abs() < 0.3, "saturn mag={}", phen.saturn.mag);
    }
}
