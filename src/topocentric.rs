//! Topocentric (WGS84) observer coordinates, apparent Alt/Az, atmospheric refraction,
//! lunar illumination, elongation, and subsolar/sublunar points.

use crate::astrometry::{apply_aberration, apply_solar_deflection, unit_vec_to_radec_deg};
use crate::frames::{
    DEG_TO_RAD, Mat3, RAD_TO_DEG, TWO_PI, Vec3, add, dot, icrs_to_true_of_date, mul_vec, norm,
    scale, sub,
};
use crate::spk::{SpkKernel, naif};
use crate::time::Time;
use crate::Result;

/// Speed of light in km/day.
const C_KM_PER_DAY: f64 = 299_792.458 * 86400.0;

/// WGS84 equatorial radius in km.
pub const WGS84_A_KM: f64 = 6378.137;

/// WGS84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// WGS84 first eccentricity squared `e^2 = f(2 - f)`.
const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);

/// Earth nominal mean angular velocity (rad/s, IERS).
const OMEGA_EARTH_RAD_S: f64 = 7.292_115_0e-5;

/// Mean lunar radius in km (IAU).
pub const MOON_RADIUS_KM: f64 = 1737.4;

/// Geographic observer on the WGS84 ellipsoid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observer {
    /// Geodetic latitude in degrees (+North, -South).
    pub lat_deg: f64,
    /// Geodetic longitude in degrees (+East, -West).
    pub lon_deg: f64,
    /// Elevation above the WGS84 ellipsoid in meters.
    pub elevation_m: f64,
}

impl Observer {
    pub const fn new(lat_deg: f64, lon_deg: f64, elevation_m: f64) -> Self {
        Self {
            lat_deg,
            lon_deg,
            elevation_m,
        }
    }

    /// Geocentric ITRF position (km) and diurnal rotation velocity (km/s) on WGS84.
    pub fn itrf_pos_vel_km(&self) -> (Vec3, Vec3) {
        let lat = self.lat_deg * DEG_TO_RAD;
        let lon = self.lon_deg * DEG_TO_RAD;
        let (sin_lat, cos_lat) = lat.sin_cos();
        let (sin_lon, cos_lon) = lon.sin_cos();

        let n = WGS84_A_KM / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();
        let h_km = self.elevation_m * 1e-3;
        let r_xy = (n + h_km) * cos_lat;

        let x = r_xy * cos_lon;
        let y = r_xy * sin_lon;
        let z = (n * (1.0 - WGS84_E2) + h_km) * sin_lat;

        let vx = -OMEGA_EARTH_RAD_S * y;
        let vy = OMEGA_EARTH_RAD_S * x;
        ([x, y, z], [vx, vy, 0.0])
    }
}

/// Topocentric apparent position of a celestial body.
#[derive(Debug, Clone, Copy)]
pub struct TopocentricPosition {
    /// Apparent altitude above the horizon in degrees (unrefracted).
    pub alt_deg: f64,
    /// Apparent azimuth in degrees (`[0, 360)`, 0 = North, 90 = East, 180 = South, 270 = West).
    pub az_deg: f64,
    /// Topocentric distance in km.
    pub distance_km: f64,
    /// Topocentric apparent right ascension (true of date) in degrees `[0, 360)`.
    pub ra_deg: f64,
    /// Topocentric apparent declination (true of date) in degrees `[-90, 90]`.
    pub dec_deg: f64,
    /// Local hour angle in degrees `[0, 360)`.
    pub lha_deg: f64,
    /// Apparent unit vector in True-of-Date equatorial frame.
    pub dir_tod: Vec3,
}

impl TopocentricPosition {
    /// Apparent altitude with Bennett atmospheric refraction applied.
    pub fn alt_refracted_deg(&self, temp_c: f64, pressure_mbar: f64) -> f64 {
        refract_altitude_deg(self.alt_deg, temp_c, pressure_mbar)
    }

    /// Apparent angular semi-diameter in degrees for a body of `body_radius_km`.
    pub fn semidiameter_deg(&self, body_radius_km: f64) -> f64 {
        (body_radius_km / self.distance_km).clamp(-1.0, 1.0).asin() * RAD_TO_DEG
    }
}

/// Bennett (1982) atmospheric refraction formula (matches Skyfield `refract()`).
/// Returns apparent refracted altitude in degrees given true unrefracted `alt_deg`.
pub fn refract_altitude_deg(alt_deg: f64, temp_c: f64, pressure_mbar: f64) -> f64 {
    if alt_deg < -1.0 || pressure_mbar <= 0.0 {
        return alt_deg;
    }
    let r_arcmin = 1.0 / ((alt_deg + 7.31 / (alt_deg + 4.4)) * DEG_TO_RAD).tan();
    let r_deg = (r_arcmin / 60.0) * (pressure_mbar / 1010.0) * (283.0 / (273.0 + temp_c));
    alt_deg + r_deg
}

#[inline]
fn transpose(m: &Mat3) -> Mat3 {
    [
        [m[0][0], m[1][0], m[2][0]],
        [m[0][1], m[1][1], m[2][1]],
        [m[0][2], m[1][2], m[2][2]],
    ]
}

/// Rotate an ITRF vector into True-of-Date equatorial frame using `gast_rad`.
#[inline]
fn itrf_to_tod(v: Vec3, gast_rad: f64) -> Vec3 {
    let (s, c) = gast_rad.sin_cos();
    [v[0] * c - v[1] * s, v[0] * s + v[1] * c, v[2]]
}

/// Precomputed per-instant topocentric observer context so Sun, Moon, and planets
/// at the same instant reuse all frame, Earth, and observer transformations.
#[derive(Debug, Clone, Copy)]
pub struct TopocentricContext {
    pub time: Time,
    pub observer: Observer,
    pub obs_pos_km: Vec3,
    pub obs_vel_km_s: Vec3,
    pub sun_pos_km: Vec3,
    pub mat_tod: Mat3,
    pub gast_rad: f64,
    pub gast_deg: f64,
    pub lst_rad: f64,
    pub zenith_tod: Vec3,
    pub north_tod: Vec3,
    pub east_tod: Vec3,
}

impl TopocentricContext {
    /// Build a reusable topocentric context for `observer` at `time`.
    pub fn at(spk: &SpkKernel, time: Time, observer: Observer) -> Result<Self> {
        let earth = spk.barycentric_state(naif::EARTH, time.jd_tdb)?;
        let sun = spk.barycentric_state(naif::SUN, time.jd_tdb)?;
        let (mat_tod, dpsi, _deps, epsa) = icrs_to_true_of_date(time.t_tt());
        let ee = crate::frames::equation_of_equinoxes(time.t_tt(), dpsi, epsa);
        let gast_rad = (time.gmst_rad() + ee).rem_euclid(TWO_PI);
        let gast_deg = gast_rad * RAD_TO_DEG;

        let (r_itrf, v_itrf) = observer.itrf_pos_vel_km();
        let r_tod = itrf_to_tod(r_itrf, gast_rad);
        let v_tod = itrf_to_tod(v_itrf, gast_rad);
        let mat_tod_t = transpose(&mat_tod);
        let r_icrs = mul_vec(&mat_tod_t, r_tod);
        let v_icrs = mul_vec(&mat_tod_t, v_tod);

        let obs_pos_km = add(earth.pos_km, r_icrs);
        let obs_vel_km_s = add(earth.vel_km_s, v_icrs);

        let lst_rad = (gast_rad + observer.lon_deg * DEG_TO_RAD).rem_euclid(TWO_PI);
        let lat_rad = observer.lat_deg * DEG_TO_RAD;
        let (sin_lat, cos_lat) = lat_rad.sin_cos();
        let (sin_lst, cos_lst) = lst_rad.sin_cos();

        let zenith_tod = [cos_lat * cos_lst, cos_lat * sin_lst, sin_lat];
        let north_tod = [-sin_lat * cos_lst, -sin_lat * sin_lst, cos_lat];
        let east_tod = [-sin_lst, cos_lst, 0.0];

        Ok(Self {
            time,
            observer,
            obs_pos_km,
            obs_vel_km_s,
            sun_pos_km: sun.pos_km,
            mat_tod,
            gast_rad,
            gast_deg,
            lst_rad,
            zenith_tod,
            north_tod,
            east_tod,
        })
    }

    /// Observe a solar system body (by NAIF ID) and return its apparent topocentric position.
    pub fn observe_body(&self, spk: &SpkKernel, target: i32) -> Result<TopocentricPosition> {
        let mut lt_days = 0.0;
        let mut p_target = [0.0; 3];
        let mut r_astrom = [0.0; 3];
        let mut dist_km = 0.0;

        for _ in 0..10 {
            let st = spk.barycentric_state(target, self.time.jd_tdb - lt_days)?;
            p_target = st.pos_km;
            r_astrom = sub(p_target, self.obs_pos_km);
            dist_km = norm(r_astrom);
            let lt_new = dist_km / C_KM_PER_DAY;
            if (lt_new - lt_days).abs() < 1e-12 {
                break;
            }
            lt_days = lt_new;
        }

        let mut u = scale(r_astrom, 1.0 / dist_km);
        if target != naif::SUN {
            let p_obs_from_sun = sub(self.obs_pos_km, self.sun_pos_km);
            let p_tgt_from_sun = sub(p_target, self.sun_pos_km);
            u = apply_solar_deflection(u, p_obs_from_sun, p_tgt_from_sun);
        }

        let u_app = apply_aberration(u, self.obs_vel_km_s);
        let dir_tod = mul_vec(&self.mat_tod, u_app);
        let (ra_deg, dec_deg) = unit_vec_to_radec_deg(dir_tod);
        let lst_deg = self.lst_rad * RAD_TO_DEG;
        let lha_deg = (lst_deg - ra_deg).rem_euclid(360.0);

        let sin_alt = dot(dir_tod, self.zenith_tod).clamp(-1.0, 1.0);
        let alt_deg = sin_alt.asin() * RAD_TO_DEG;
        let north = dot(dir_tod, self.north_tod);
        let east = dot(dir_tod, self.east_tod);
        let az_deg = east.atan2(north).rem_euclid(TWO_PI) * RAD_TO_DEG;

        Ok(TopocentricPosition {
            alt_deg,
            az_deg,
            distance_km: dist_km,
            ra_deg,
            dec_deg,
            lha_deg,
            dir_tod,
        })
    }

    /// Apparent topocentric illuminated fraction of the Moon (`0.0..=1.0`),
    /// matching Skyfield's `observer.at(t).observe(moon).apparent().fraction_illuminated(sun)`.
    pub fn moon_illuminated_fraction(&self, spk: &SpkKernel) -> Result<f64> {
        // Light-time to Moon
        let mut lt_m = 0.0;
        let mut p_moon = [0.0; 3];
        for _ in 0..5 {
            p_moon = spk.barycentric_state(naif::MOON, self.time.jd_tdb - lt_m)?.pos_km;
            lt_m = norm(sub(p_moon, self.obs_pos_km)) / C_KM_PER_DAY;
        }
        let r_obs_from_moon = sub(self.obs_pos_km, p_moon);
        let r_sun_from_moon = sub(self.sun_pos_km, p_moon);
        let cos_phase = (dot(r_obs_from_moon, r_sun_from_moon)
            / (norm(r_obs_from_moon) * norm(r_sun_from_moon)))
            .clamp(-1.0, 1.0);
        Ok(0.5 * (1.0 + cos_phase))
    }
}

/// Geocentric illuminated fraction of the Moon (`0.0..=1.0`) at `time`.
pub fn geocentric_moon_illuminated_fraction(spk: &SpkKernel, time: Time) -> Result<f64> {
    let earth = spk.barycentric_state(naif::EARTH, time.jd_tdb)?.pos_km;
    let sun = spk.barycentric_state(naif::SUN, time.jd_tdb)?.pos_km;
    let mut lt_m = 0.0;
    let mut p_moon = [0.0; 3];
    for _ in 0..5 {
        p_moon = spk.barycentric_state(naif::MOON, time.jd_tdb - lt_m)?.pos_km;
        lt_m = norm(sub(p_moon, earth)) / C_KM_PER_DAY;
    }
    let r_e_from_m = sub(earth, p_moon);
    let r_s_from_m = sub(sun, p_moon);
    let cos_phase = (dot(r_e_from_m, r_s_from_m) / (norm(r_e_from_m) * norm(r_s_from_m)))
        .clamp(-1.0, 1.0);
    Ok(0.5 * (1.0 + cos_phase))
}

/// Geocentric apparent angular separation (elongation) in degrees between Sun and Moon.
pub fn geocentric_sun_moon_elongation_deg(spk: &SpkKernel, time: Time) -> Result<f64> {
    let ctx = crate::astrometry::GeocentricContext::at(spk, time)?;
    let sun = ctx.observe_body(spk, naif::SUN)?;
    let moon = ctx.observe_body(spk, naif::MOON)?;
    let (s_sd, s_cd) = (sun.dec_deg * DEG_TO_RAD).sin_cos();
    let (m_sd, m_cd) = (moon.dec_deg * DEG_TO_RAD).sin_cos();
    let dra = (sun.ra_deg - moon.ra_deg) * DEG_TO_RAD;
    let cos_sep = (s_sd * m_sd + s_cd * m_cd * dra.cos()).clamp(-1.0, 1.0);
    Ok(cos_sep.acos() * RAD_TO_DEG)
}

/// Subpoint `(lat_deg, lon_deg)` on Earth directly beneath a body at `time`.
/// `lat_deg` is in `[-90, 90]`, `lon_deg` in `[-180, 180)`.
pub fn subpoint_deg(spk: &SpkKernel, time: Time, target: i32) -> Result<(f64, f64)> {
    let ctx = crate::astrometry::GeocentricContext::at(spk, time)?;
    let app = ctx.observe_body(spk, target)?;
    let lon_deg = (app.ra_deg - ctx.gast_deg + 180.0).rem_euclid(360.0) - 180.0;
    Ok((app.dec_deg, lon_deg))
}

/// Convenience: topocentric apparent altitude of the Sun (degrees, unrefracted).
pub fn sun_altitude_deg(spk: &SpkKernel, time: Time, observer: Observer) -> Result<f64> {
    let ctx = TopocentricContext::at(spk, time, observer)?;
    Ok(ctx.observe_body(spk, naif::SUN)?.alt_deg)
}

/// Convenience: topocentric apparent altitude of the Moon (degrees, unrefracted).
pub fn moon_altitude_deg(spk: &SpkKernel, time: Time, observer: Observer) -> Result<f64> {
    let ctx = TopocentricContext::at(spk, time, observer)?;
    Ok(ctx.observe_body(spk, naif::MOON)?.alt_deg)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeScale;
    use std::path::PathBuf;

    fn load_test_data() -> (SpkKernel, TimeScale) {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let spk = SpkKernel::open(root.join("data/de440s.bsp")).expect("de440s.bsp");
        let ts = TimeScale::from_finals2000a(root.join("data/finals2000A.all")).expect("finals2000A.all");
        (spk, ts)
    }

    #[test]
    fn test_topocentric_sun_moon_matches_skyfield() {
        let (spk, ts) = load_test_data();
        let obs = Observer::new(50.407, 4.270, 180.0); // Anderlues
        let t = ts.utc(2027, 3, 21, 12, 0, 0.0);
        let ctx = TopocentricContext::at(&spk, t, obs).unwrap();
        let sun = ctx.observe_body(&spk, naif::SUN).unwrap();
        let moon = ctx.observe_body(&spk, naif::MOON).unwrap();
        let illum = ctx.moon_illuminated_fraction(&spk).unwrap();
        let elong = geocentric_sun_moon_elongation_deg(&spk, t).unwrap();

        // Python Skyfield reference:
        // SUN: 39.80373 183.204514 148997948.3
        // MOON: -36.434388 18.415263 373265.7 0.988357
        // ELONG: 167.287436
        assert!((sun.alt_deg - 39.80373).abs() < 1e-3, "sun alt = {}", sun.alt_deg);
        assert!((sun.az_deg - 183.204514).abs() < 1e-3, "sun az = {}", sun.az_deg);
        assert!((sun.distance_km - 148997948.3).abs() < 5.0, "sun dist = {}", sun.distance_km);

        assert!((moon.alt_deg - (-36.434388)).abs() < 1e-3, "moon alt = {}", moon.alt_deg);
        assert!((moon.az_deg - 18.415263).abs() < 1e-3, "moon az = {}", moon.az_deg);
        assert!((moon.distance_km - 373265.7).abs() < 1.0, "moon dist = {}", moon.distance_km);
        assert!((illum - 0.988357).abs() < 1e-4, "illum = {}", illum);
        assert!((elong - 167.287436).abs() < 1e-3, "elong = {}", elong);
    }
}

