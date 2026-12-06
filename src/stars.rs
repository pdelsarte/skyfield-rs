//! Star propagation (Hipparcos J2000 proper motion, annual parallax, solar gravitational
//! deflection, relativistic stellar aberration) and true-of-date apparent coordinates (`AV`/`SHA`, `Dec`).

use crate::astrometry::{AU_KM, GeocentricContext, apply_aberration, apply_solar_deflection, unit_vec_to_radec_deg};
use crate::frames::{ARCSEC_TO_RAD, DEG_TO_RAD, mul_vec, norm, scale, sub};
use crate::time::{DAYS_PER_CENTURY, JD_J2000};
use serde::{Deserialize, Serialize};

const DAYS_PER_JULIAN_YEAR: f64 = DAYS_PER_CENTURY / 100.0; // 365.25

/// A catalog star at epoch J2000.0 (ICRS).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Star {
    pub name: String,
    /// Right Ascension at J2000.0 in hours `[0, 24)`.
    pub ra_hours: f64,
    /// Declination at J2000.0 in degrees `[-90, +90]`.
    pub dec_deg: f64,
    /// Proper motion in RA * cos(dec) in milliarcseconds per year (`pm_ra_cosdec`).
    pub pm_ra_mas_yr: f64,
    /// Proper motion in Dec in milliarcseconds per year.
    pub pm_dec_mas_yr: f64,
    /// Annual parallax in milliarcseconds.
    pub parallax_mas: f64,
}

/// Apparent true-of-date coordinates of a star.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ApparentStar {
    /// Apparent Right Ascension (true of date) in degrees `[0, 360)`.
    pub ra_deg: f64,
    /// Sidereal Hour Angle (`AV` / `SHA = 360° - RA`) in degrees `[0, 360)`.
    pub sha_deg: f64,
    /// Apparent Declination (true of date) in degrees `[-90, +90]`.
    pub dec_deg: f64,
}

impl Star {
    /// Compute the apparent true-of-date position of this star from `ctx`.
    pub fn apparent(&self, ctx: &GeocentricContext) -> ApparentStar {
        let ra0 = (self.ra_hours * 15.0) * DEG_TO_RAD;
        let dec0 = self.dec_deg * DEG_TO_RAD;

        let (sin_ra, cos_ra) = ra0.sin_cos();
        let (sin_dec, cos_dec) = dec0.sin_cos();

        // Unit vector at J2000.0 (ICRS)
        let u0 = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];

        // Orthogonal tangent basis vectors (East in RA, North in Dec)
        let p_vec = [-sin_ra, cos_ra, 0.0];
        let q_vec = [-sin_dec * cos_ra, -sin_dec * sin_ra, cos_dec];

        // Space motion propagation over dt_years (TDB since J2000.0)
        let dt_years = (ctx.time.jd_tdb - JD_J2000) / DAYS_PER_JULIAN_YEAR;
        let pm_ra_rad = (self.pm_ra_mas_yr * 1e-3) * ARCSEC_TO_RAD * dt_years;
        let pm_dec_rad = (self.pm_dec_mas_yr * 1e-3) * ARCSEC_TO_RAD * dt_years;

        // Annual parallax shift: -parallax_rad * (earth_pos_au)
        let plx_rad = (self.parallax_mas.max(0.0) * 1e-3) * ARCSEC_TO_RAD;
        let earth_au = scale(ctx.earth_pos_km, 1.0 / AU_KM);

        let r_astrom = [
            u0[0] + pm_ra_rad * p_vec[0] + pm_dec_rad * q_vec[0] - plx_rad * earth_au[0],
            u0[1] + pm_ra_rad * p_vec[1] + pm_dec_rad * q_vec[1] - plx_rad * earth_au[1],
            u0[2] + pm_ra_rad * p_vec[2] + pm_dec_rad * q_vec[2] - plx_rad * earth_au[2],
        ];
        let u_astrom = scale(r_astrom, 1.0 / norm(r_astrom));

        // Solar gravitational light deflection (star at infinity -> q ≈ u_astrom)
        let p_obs_from_sun = sub(ctx.earth_pos_km, ctx.sun_pos_km);
        let p_star_far = scale(u_astrom, 1e15);
        let u_def = apply_solar_deflection(u_astrom, p_obs_from_sun, p_star_far);

        // Relativistic stellar aberration
        let u_app = apply_aberration(u_def, ctx.earth_vel_km_s);

        // Rotate ICRS -> True Equator & Equinox of Date
        let v_tod = mul_vec(&ctx.mat_tod, u_app);
        let (ra_deg, dec_deg) = unit_vec_to_radec_deg(v_tod);
        let sha_deg = (360.0 - ra_deg).rem_euclid(360.0);

        ApparentStar {
            ra_deg,
            sha_deg,
            dec_deg,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spk::SpkKernel;
    use crate::time::TimeScale;
    use std::path::PathBuf;

    #[test]
    fn test_stars_match_skyfield_reference() {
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

        let catalog = [
            Star {
                name: "Polaris".into(),
                ra_hours: 2.530301028,
                dec_deg: 89.26410944,
                pm_ra_mas_yr: 44.48,
                pm_dec_mas_yr: -11.85,
                parallax_mas: 7.54,
            },
            Star {
                name: "Sirius".into(),
                ra_hours: 6.752481,
                dec_deg: -16.716116,
                pm_ra_mas_yr: -546.01,
                pm_dec_mas_yr: -1223.08,
                parallax_mas: 379.21,
            },
            Star {
                name: "Vega".into(),
                ra_hours: 18.615649,
                dec_deg: 38.783689,
                pm_ra_mas_yr: 200.94,
                pm_dec_mas_yr: 286.23,
                parallax_mas: 130.23,
            },
        ];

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
            let ctx = GeocentricContext::at(&spk, t).unwrap();

            for star in &catalog {
                let app = star.apparent(&ctx);
                let exp = &epoch["stars"][&star.name];
                let exp_sha = exp["sha_deg"].as_f64().unwrap();
                let exp_dec = exp["dec_deg"].as_f64().unwrap();

                let mut d_sha = (app.sha_deg - exp_sha).abs();
                if d_sha > 180.0 {
                    d_sha = 360.0 - d_sha;
                }
                // For Polaris (dec ~ 89.3°), RA/SHA sensitivity is amplified by 1/cos(dec) ~ 80x;
                // true angular separation on the sky is d_sha * cos(dec).
                let sky_sep_arcmin = (d_sha * app.dec_deg.to_radians().cos()) * 60.0;
                let d_dec_arcmin = (app.dec_deg - exp_dec).abs() * 60.0;

                assert!(
                    sky_sep_arcmin < 0.005,
                    "Star {} SHA sky sep mismatch at {:?}: {sky_sep_arcmin:.5}' (d_sha={:.5}')",
                    star.name,
                    ut1,
                    d_sha * 60.0
                );
                assert!(
                    d_dec_arcmin < 0.005,
                    "Star {} Dec mismatch at {:?}: {d_dec_arcmin:.5}'",
                    star.name,
                    ut1
                );
            }
        }
    }
}
