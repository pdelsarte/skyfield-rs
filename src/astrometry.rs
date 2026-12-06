//! High-precision geocentric astrometry: light-time iteration, general-relativistic
//! solar light deflection, relativistic stellar aberration, true-of-date RA/Dec, GHA,
//! horizontal parallax, and semi-diameter.

use crate::frames::{
    Mat3, RAD_TO_DEG, TWO_PI, Vec3, add, dot, icrs_to_true_of_date, mul_vec, norm, scale, sub,
};
use crate::spk::{SpkKernel, naif};
use crate::time::{SECONDS_PER_DAY, Time};
use crate::Result;
use serde::{Deserialize, Serialize};

/// Speed of light in km/s (exact SI definition).
pub const C_KM_PER_S: f64 = 299_792.458;

/// Speed of light in km/day.
pub const C_KM_PER_DAY: f64 = C_KM_PER_S * SECONDS_PER_DAY;

/// Astronomical Unit in km (IAU 2012 exact definition).
pub const AU_KM: f64 = 149_597_870.7;

/// Schwarzschild radius of the Sun: `2 * G * M_sun / c^2` in km.
const SUN_SCHWARZSCHILD_KM: f64 = 2.953_250_076_5;

/// Earth equatorial radius (WGS84) in km.
pub const EARTH_RADIUS_KM: f64 = 6378.137;

/// Solar physical radius in km (IAU nominal for nautical almanac semi-diameter).
pub const SUN_RADIUS_KM: f64 = 696_000.0;

/// Apparent geocentric true-of-date coordinates of a celestial body.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ApparentPosition {
    /// Right Ascension (true equator & equinox of date) in degrees `[0, 360)`.
    pub ra_deg: f64,
    /// Declination (true equator & equinox of date) in degrees `[-90, +90]`.
    pub dec_deg: f64,
    /// Greenwich Hour Angle (`AHvo` / `AHao` = `GAST - RA`) in degrees `[0, 360)`.
    pub gha_deg: f64,
    /// Geocentric distance in km.
    pub dist_km: f64,
    /// Equatorial horizontal parallax (`π`) in arcminutes.
    pub hp_arcmin: f64,
}

/// Apply general-relativistic gravitational light deflection due to the Sun (USNO Circ. 179).
#[inline]
pub fn apply_solar_deflection(u: Vec3, p_obs_from_sun: Vec3, p_target_from_sun: Vec3) -> Vec3 {
    let e_dist = norm(p_obs_from_sun);
    let q_dist = norm(p_target_from_sun);
    if e_dist < 1.0 || q_dist < 1.0 {
        return u;
    }
    let e = scale(p_obs_from_sun, 1.0 / e_dist);
    let q = scale(p_target_from_sun, 1.0 / q_dist);
    let denom = 1.0 + dot(q, e);
    if denom.abs() < 1e-12 {
        return u;
    }
    let factor = SUN_SCHWARZSCHILD_KM / (e_dist * denom);
    let uq = dot(u, q);
    let eu = dot(e, u);
    let du = sub(scale(e, uq), scale(q, eu));
    let u_def = add(u, scale(du, factor));
    let n = norm(u_def);
    scale(u_def, 1.0 / n)
}

/// Apply relativistic stellar aberration (USNO Circ. 179 / SOFA `iauAb`).
#[inline]
pub fn apply_aberration(u: Vec3, v_obs_km_s: Vec3) -> Vec3 {
    let beta = scale(v_obs_km_s, 1.0 / C_KM_PER_S);
    let beta2 = dot(beta, beta);
    let inv_gamma = (1.0 - beta2).sqrt();
    let u_dot_beta = dot(u, beta);
    let denom = 1.0 + u_dot_beta;
    let coeff_beta = 1.0 + u_dot_beta / (1.0 + inv_gamma);
    let num = add(scale(u, inv_gamma), scale(beta, coeff_beta));
    let res = scale(num, 1.0 / denom);
    let n = norm(res);
    scale(res, 1.0 / n)
}

/// Convert a true-of-date unit vector to `(ra_deg, dec_deg)`.
#[inline]
pub fn unit_vec_to_radec_deg(v: Vec3) -> (f64, f64) {
    let ra_rad = v[1].atan2(v[0]).rem_euclid(TWO_PI);
    let dec_rad = v[2].clamp(-1.0, 1.0).asin();
    (ra_rad * RAD_TO_DEG, dec_rad * RAD_TO_DEG)
}

/// Precomputed per-instant Earth/Sun/Frame context so multiple bodies and stars
/// at the same instant share all expensive frame & Earth computations.
#[derive(Debug, Clone, Copy)]
pub struct GeocentricContext {
    pub time: Time,
    pub earth_pos_km: Vec3,
    pub earth_vel_km_s: Vec3,
    pub sun_pos_km: Vec3,
    pub mat_tod: Mat3,
    pub gast_deg: f64,
}

impl GeocentricContext {
    /// Build a reusable geocentric context at `time`.
    pub fn at(spk: &SpkKernel, time: Time) -> Result<Self> {
        let earth = spk.barycentric_state(naif::EARTH, time.jd_tdb)?;
        let sun = spk.barycentric_state(naif::SUN, time.jd_tdb)?;
        let (mat_tod, dpsi, _deps, epsa) = icrs_to_true_of_date(time.t_tt());
        let ee = crate::frames::equation_of_equinoxes(time.t_tt(), dpsi, epsa);
        let gast_deg = (time.gmst_rad() + ee).rem_euclid(TWO_PI) * RAD_TO_DEG;
        Ok(Self {
            time,
            earth_pos_km: earth.pos_km,
            earth_vel_km_s: earth.vel_km_s,
            sun_pos_km: sun.pos_km,
            mat_tod,
            gast_deg,
        })
    }

    /// Observe a solar system body (by NAIF ID) and return its apparent geocentric true-of-date coordinates.
    pub fn observe_body(&self, spk: &SpkKernel, target: i32) -> Result<ApparentPosition> {
        // 1. Light-time iteration
        let mut lt_days = 0.0;
        let mut p_target = [0.0; 3];
        let mut r_astrom = [0.0; 3];
        let mut dist_km = 0.0;

        for _ in 0..10 {
            let st = spk.barycentric_state(target, self.time.jd_tdb - lt_days)?;
            p_target = st.pos_km;
            r_astrom = sub(p_target, self.earth_pos_km);
            dist_km = norm(r_astrom);
            let lt_new = dist_km / C_KM_PER_DAY;
            if (lt_new - lt_days).abs() < 1e-12 {
                break;
            }
            lt_days = lt_new;
        }

        let mut u = scale(r_astrom, 1.0 / dist_km);

        // 2. Solar gravitational light deflection (skip for Sun itself)
        if target != naif::SUN {
            let p_obs_from_sun = sub(self.earth_pos_km, self.sun_pos_km);
            let p_tgt_from_sun = sub(p_target, self.sun_pos_km);
            u = apply_solar_deflection(u, p_obs_from_sun, p_tgt_from_sun);
        }

        // 3. Relativistic stellar aberration
        let u_app = apply_aberration(u, self.earth_vel_km_s);

        // 4. Rotate ICRS -> True Equator & Equinox of Date
        let v_tod = mul_vec(&self.mat_tod, u_app);
        let (ra_deg, dec_deg) = unit_vec_to_radec_deg(v_tod);
        let gha_deg = (self.gast_deg - ra_deg).rem_euclid(360.0);
        let hp_arcmin = (EARTH_RADIUS_KM / dist_km).asin().to_degrees() * 60.0;

        Ok(ApparentPosition {
            ra_deg,
            dec_deg,
            gha_deg,
            dist_km,
            hp_arcmin,
        })
    }
}

/// Solar semi-diameter in arcminutes from geocentric distance in km.
#[inline]
pub fn sun_semidiameter_arcmin(dist_km: f64) -> f64 {
    (SUN_RADIUS_KM / dist_km).asin().to_degrees() * 60.0
}

/// Lunar semi-diameter in arcminutes from horizontal parallax (French Nautical Almanac: `0.2725 * π`).
#[inline]
pub fn moon_semidiameter_arcmin(hp_arcmin: f64) -> f64 {
    0.2725 * hp_arcmin
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeScale;
    use std::path::PathBuf;

    #[test]
    fn test_apparent_positions_match_skyfield_reference() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let bsp_path = root.join("data/de440s.bsp");
        let finals_path = root.join("data/finals2000A.all");
        if !bsp_path.is_file() || !finals_path.is_file() {
            return;
        }
        let spk = SpkKernel::open(&bsp_path).unwrap();
        let ts = TimeScale::from_finals2000a(&finals_path).unwrap();
        let ref_path = root.join("validation/reference_skyfield.json");
        let ref_json: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(ref_path).unwrap()).unwrap();

        let body_map = [
            ("sun", naif::SUN),
            ("moon", naif::MOON),
            ("venus", naif::VENUS),
            ("mars", naif::MARS_BARYCENTER),
            ("jupiter", naif::JUPITER_BARYCENTER),
            ("saturn", naif::SATURN_BARYCENTER),
        ];

        for epoch in ref_json["epochs"].as_array().unwrap() {
            let ut1 = epoch["ut1"].as_array().unwrap();
            let year = ut1[0].as_i64().unwrap();
            let t_e2e = ts.ut1(
                year as i32,
                ut1[1].as_u64().unwrap() as u32,
                ut1[2].as_u64().unwrap() as u32,
                ut1[3].as_u64().unwrap() as u32,
                ut1[4].as_u64().unwrap() as u32,
                ut1[5].as_f64().unwrap(),
            );
            // Exact-epoch Time matching Skyfield's Delta-T model (isolates astrometry from 1850/2149 Delta-T extrapolation)
            let t_exact = Time {
                jd_ut1: epoch["jd_ut1"].as_f64().unwrap(),
                jd_tt: epoch["jd_tt"].as_f64().unwrap(),
                jd_tdb: epoch["jd_tdb"].as_f64().unwrap(),
                delta_t: epoch["delta_t"].as_f64().unwrap(),
            };
            let ctx_exact = GeocentricContext::at(&spk, t_exact).unwrap();
            let ctx_e2e = GeocentricContext::at(&spk, t_e2e).unwrap();

            for (name, id) in body_map {
                let exp = &epoch["apparent"][name];
                let exp_gha = exp["gha_deg"].as_f64().unwrap();
                let exp_dec = exp["dec_deg"].as_f64().unwrap();
                let exp_hp = exp["hp_arcmin"].as_f64().unwrap();

                // 1. Pure astrometry equivalence across ALL 300 years (1850-2149): < 0.001' (0.06 arcsec)
                let app = ctx_exact.observe_body(&spk, id).unwrap();
                let mut d_gha = (app.gha_deg - exp_gha).abs();
                if d_gha > 180.0 {
                    d_gha = 360.0 - d_gha;
                }
                let d_gha_arcmin = d_gha * 60.0;
                let d_dec_arcmin = (app.dec_deg - exp_dec).abs() * 60.0;
                let d_hp = (app.hp_arcmin - exp_hp).abs();

                assert!(
                    d_gha_arcmin < 0.001,
                    "Astrometry GHA mismatch for {name} at {:?}: diff={d_gha_arcmin:.6}'",
                    ut1
                );
                assert!(
                    d_dec_arcmin < 0.001,
                    "Astrometry Dec mismatch for {name} at {:?}: diff={d_dec_arcmin:.6}'",
                    ut1
                );
                assert!(
                    d_hp < 0.001,
                    "HP mismatch for {name} at {:?}: diff={d_hp:.6}'",
                    ut1
                );

                // 2. End-to-end UT1 -> finals2000A.all -> Apparent for 1973-2027: < 0.002'
                if (1973..=2027).contains(&year) {
                    let app_e2e = ctx_e2e.observe_body(&spk, id).unwrap();
                    let mut d_gha_e2e = (app_e2e.gha_deg - exp_gha).abs();
                    if d_gha_e2e > 180.0 {
                        d_gha_e2e = 360.0 - d_gha_e2e;
                    }
                    assert!(
                        d_gha_e2e * 60.0 < 0.002,
                        "End-to-end GHA mismatch for {name} at {:?}: diff={:.6}'",
                        ut1,
                        d_gha_e2e * 60.0
                    );
                    assert!(
                        (app_e2e.dec_deg - exp_dec).abs() * 60.0 < 0.002,
                        "End-to-end Dec mismatch for {name} at {:?}: diff={:.6}'",
                        ut1,
                        (app_e2e.dec_deg - exp_dec).abs() * 60.0
                    );
                }
            }
        }
    }
}
