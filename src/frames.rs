//! Reference frame transformations: IAU 2006 precession + frame bias (Fukushima-Williams),
//! IAU 2000B nutation (77 lunisolar terms, ~1 mas accuracy), obliquity, and Equation of the Equinoxes.

use std::f64::consts::PI;

pub const TWO_PI: f64 = 2.0 * PI;
pub const ARCSEC_TO_RAD: f64 = PI / (180.0 * 3600.0);
pub const DEG_TO_RAD: f64 = PI / 180.0;
pub const RAD_TO_DEG: f64 = 180.0 / PI;

pub type Vec3 = [f64; 3];
pub type Mat3 = [[f64; 3]; 3];

#[inline]
pub fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn norm(v: Vec3) -> f64 {
    dot(v, v).sqrt()
}

#[inline]
pub fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale(v: Vec3, s: f64) -> Vec3 {
    [v[0] * s, v[1] * s, v[2] * s]
}

#[inline]
pub fn mul_vec(m: &Mat3, v: Vec3) -> Vec3 {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

#[inline]
pub fn mul_mat(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    out
}

/// Active rotation around X axis (SOFA `iauRx` convention: rotates frame by +angle).
#[inline]
pub fn rot_x(phi: f64) -> Mat3 {
    let (s, c) = phi.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
}

/// Active rotation around Z axis (SOFA `iauRz` convention: rotates frame by +angle).
#[inline]
pub fn rot_z(psi: f64) -> Mat3 {
    let (s, c) = psi.sin_cos();
    [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]
}

/// Mean obliquity of the ecliptic (IAU 2006, SOFA `iauObl06`), in radians.
/// `t` is Julian centuries of TT since J2000.0.
pub fn mean_obliquity_iau2006(t: f64) -> f64 {
    (84381.406
        + (-46.836769
            + (-0.0001831 + (0.00200340 + (-0.000000576 - 0.0000000434 * t) * t) * t) * t)
            * t)
        * ARCSEC_TO_RAD
}

/// IAU 2006 Fukushima-Williams precession + frame bias angles (radians):
/// `(gamb, phib, psib, epsa)` (SOFA `iauPfw06`).
pub fn pfw06_angles(t: f64) -> (f64, f64, f64, f64) {
    let gamb = (-0.052928
        + (10.556378
            + (0.4932044 + (-0.00031238 + (-0.000002788 + 0.0000000260 * t) * t) * t) * t)
            * t)
        * ARCSEC_TO_RAD;
    let phib = (84381.412819
        + (-46.811016
            + (0.0511268 + (0.00053289 + (-0.000000440 - 0.0000000176 * t) * t) * t) * t)
            * t)
        * ARCSEC_TO_RAD;
    let psib = (-0.041775
        + (5038.481484
            + (1.5584175 + (-0.00018522 + (-0.000026452 - 0.0000000148 * t) * t) * t) * t)
            * t)
        * ARCSEC_TO_RAD;
    let epsa = mean_obliquity_iau2006(t);
    (gamb, phib, psib, epsa)
}

/// Form rotation matrix from Fukushima-Williams angles (SOFA `iauFw2m`):
/// `R = R_x(-eps) * R_z(-psi) * R_x(phi) * R_z(gam)`.
pub fn fw2m(gamb: f64, phib: f64, psib: f64, eps: f64) -> Mat3 {
    let m1 = mul_mat(&rot_x(phib), &rot_z(gamb));
    let m2 = mul_mat(&rot_z(-psib), &m1);
    mul_mat(&rot_x(-eps), &m2)
}

/// Combined Frame Bias + Precession + Nutation matrix (ICRS -> True Equator and Equinox of Date).
/// Uses SOFA `iauPnm06a` via Fukushima-Williams angles with IAU 2000B nutation (accurate to ~1 mas).
pub fn icrs_to_true_of_date(t_tt_centuries: f64) -> (Mat3, f64, f64, f64) {
    let (gamb, phib, psib, epsa) = pfw06_angles(t_tt_centuries);
    let (dpsi, deps) = nutation_iau2000b(t_tt_centuries);
    // Applying nutation directly in Fukushima-Williams angles (exact SOFA `iauPnm06a` method)
    let mat = fw2m(gamb, phib, psib + dpsi, epsa + deps);
    (mat, dpsi, deps, epsa)
}

/// Equation of the Equinoxes (IAU 2000, radians) = `dpsi * cos(epsa) + complementary terms`.
pub fn equation_of_equinoxes(t: f64, dpsi: f64, epsa: f64) -> f64 {
    // Longitude of Moon's ascending node (Omega) in radians
    let om = (450160.398036 + (-6962890.5431 + (7.4722 + (0.007702 - 0.00005939 * t) * t) * t) * t)
        * ARCSEC_TO_RAD;
    // Principal complementary terms (IERS Conventions 2010, Table 5.2c, > 0.0001")
    let ee_ct = (0.00264096 * om.sin()
        + 0.00006352 * (2.0 * om).sin()
        - 0.00000087 * t * om.sin())
        * ARCSEC_TO_RAD;
    dpsi * epsa.cos() + ee_ct
}

/// IAU 2000B nutation `(dpsi, deps)` in radians (SOFA `iauNut00b`, 77 lunisolar terms).
/// Accuracy: better than 1 milliarcsecond (0.000017 arcmin) for 1900-2100, ~2 mas for 1850-2150.
pub fn nutation_iau2000b(t: f64) -> (f64, f64) {
    const TURNAS: f64 = 1296000.0; // arcseconds in a full circle
    const U2R: f64 = ARCSEC_TO_RAD / 1e7; // 0.1 microarcsecond -> radians

    // Fundamental (Delaunay) arguments in radians (Simon et al. 1994 / IAU 2000B)
    let el = (485868.249036 + (1717915923.2178_f64 * t)).rem_euclid(TURNAS) * ARCSEC_TO_RAD;
    let elp = (1287104.79305 + (129596581.0481_f64 * t)).rem_euclid(TURNAS) * ARCSEC_TO_RAD;
    let f = (335779.526232 + (1739527262.8478_f64 * t)).rem_euclid(TURNAS) * ARCSEC_TO_RAD;
    let d = (1072260.70369 + (1602961601.2090_f64 * t)).rem_euclid(TURNAS) * ARCSEC_TO_RAD;
    let om = (450160.398036 + (-6962890.5431_f64 * t)).rem_euclid(TURNAS) * ARCSEC_TO_RAD;

    // 77 lunisolar terms: (nl, nlp, nf, nd, nom, sp, spt, cp, ce, cet, se) in 0.1 microarcseconds
    #[rustfmt::skip]
    const XLS: [(i8, i8, i8, i8, i8, f64, f64, f64, f64, f64, f64); 77] = [
        ( 0,  0,  0,  0,  1, -172064161.0, -174666.0,   33386.0,  92052331.0,   9086.0,  15377.0),
        ( 0,  0,  2, -2,  2,  -13170906.0,   -1675.0,  -13696.0,   5730336.0,  -3015.0,  -4587.0),
        ( 0,  0,  2,  0,  2,   -2276413.0,    -234.0,    2796.0,    978459.0,   -485.0,   1374.0),
        ( 0,  0,  0,  0,  2,    2074554.0,     207.0,    -698.0,   -897492.0,    470.0,   -291.0),
        ( 0,  1,  0,  0,  0,    1475877.0,   -3633.0,   11817.0,     73871.0,   -184.0,  -1924.0),
        ( 0,  1,  2, -2,  2,    -516821.0,    1226.0,    -524.0,    224386.0,   -677.0,   -174.0),
        ( 1,  0,  0,  0,  0,     711159.0,      73.0,    -872.0,     -6750.0,      0.0,    358.0),
        ( 0,  0,  2,  0,  1,    -387298.0,    -367.0,     380.0,    200728.0,     18.0,    318.0),
        ( 1,  0,  2,  0,  2,    -301461.0,     -36.0,     816.0,    129025.0,    -63.0,    367.0),
        ( 0, -1,  2, -2,  2,     215829.0,    -494.0,     111.0,    -95929.0,    299.0,    132.0),
        ( 0,  0,  2, -2,  1,     128227.0,     137.0,     181.0,    -68982.0,     -9.0,     39.0),
        (-1,  0,  2,  0,  2,     123457.0,      11.0,      19.0,    -53311.0,     32.0,     -4.0),
        (-1,  0,  0,  2,  0,     156994.0,      10.0,    -168.0,     -1235.0,      0.0,     82.0),
        ( 1,  0,  0,  0,  1,      63110.0,      63.0,      27.0,    -33228.0,      0.0,     -9.0),
        (-1,  0,  0,  0,  1,     -57976.0,     -63.0,    -189.0,     31429.0,      0.0,    -75.0),
        (-1,  0,  2,  2,  2,     -59641.0,     -11.0,     149.0,     25543.0,    -11.0,     66.0),
        ( 1,  0,  2,  0,  1,     -51613.0,     -42.0,     129.0,     26366.0,      0.0,     78.0),
        (-2,  0,  2,  0,  1,      45893.0,      50.0,      31.0,    -24236.0,    -10.0,     20.0),
        ( 0,  0,  0,  2,  0,      63384.0,      11.0,    -150.0,     -1220.0,      0.0,     29.0),
        ( 0,  0,  2,  2,  2,     -38571.0,      -1.0,     158.0,     16452.0,    -11.0,     68.0),
        ( 0, -2,  2, -2,  2,      32481.0,       0.0,       0.0,    -13870.0,      0.0,      0.0),
        (-2,  0,  0,  2,  0,     -47722.0,       0.0,     -18.0,       477.0,      0.0,    -25.0),
        ( 2,  0,  2,  0,  2,     -31046.0,      -1.0,     131.0,     13238.0,    -11.0,     59.0),
        ( 1,  0,  2, -2,  2,      28593.0,       0.0,      -1.0,    -12338.0,     10.0,     -3.0),
        (-1,  0,  2,  0,  1,      20441.0,      21.0,      10.0,    -10758.0,      0.0,     -3.0),
        ( 2,  0,  0,  0,  0,      29243.0,       0.0,     -74.0,      -609.0,      0.0,     13.0),
        ( 0,  0,  2,  0,  0,      25887.0,       0.0,     -66.0,      -550.0,      0.0,     11.0),
        ( 0,  1,  0,  0,  1,     -14053.0,     -25.0,      79.0,      8551.0,     -2.0,    -45.0),
        (-1,  0,  0,  2,  1,      15164.0,      10.0,      11.0,     -8001.0,      0.0,     -1.0),
        ( 0,  2,  2, -2,  2,     -15794.0,      72.0,     -16.0,      6850.0,    -42.0,     -5.0),
        ( 0,  0, -2,  2,  0,      21783.0,       0.0,      13.0,      -167.0,      0.0,     13.0),
        ( 1,  0,  0, -2,  1,     -12873.0,     -10.0,     -37.0,      6953.0,      0.0,    -14.0),
        ( 0, -1,  0,  0,  1,     -12654.0,      11.0,      63.0,      6415.0,      0.0,     26.0),
        (-1,  0,  2,  2,  1,     -10204.0,       0.0,      25.0,      5222.0,      0.0,     15.0),
        ( 0,  2,  0,  0,  0,      16707.0,     -85.0,     -10.0,       168.0,     -1.0,     10.0),
        ( 1,  0,  2,  2,  2,      -7691.0,       0.0,      44.0,      3268.0,      0.0,     19.0),
        (-2,  0,  2,  0,  0,     -11024.0,       0.0,     -14.0,       104.0,      0.0,      2.0),
        ( 0,  1,  2,  0,  2,       7566.0,     -21.0,     -11.0,     -3250.0,      0.0,     -5.0),
        ( 0,  0,  2,  2,  1,      -6637.0,     -11.0,      25.0,      3353.0,      0.0,     14.0),
        ( 0, -1,  2,  0,  2,      -7141.0,      21.0,       8.0,      3070.0,      0.0,      4.0),
        ( 0,  0,  0,  2,  1,      -6302.0,     -11.0,       2.0,      3272.0,      0.0,      4.0),
        ( 1,  0,  2, -2,  1,       5800.0,      10.0,       2.0,     -3045.0,      0.0,     -1.0),
        ( 2,  0,  2, -2,  2,       6443.0,       0.0,      -7.0,     -2768.0,      0.0,     -4.0),
        (-2,  0,  0,  2,  1,      -5774.0,     -11.0,     -15.0,      3041.0,      0.0,     -5.0),
        ( 2,  0,  2,  0,  1,      -5350.0,       0.0,      21.0,      2695.0,      0.0,     12.0),
        ( 0, -1,  2, -2,  1,      -4752.0,     -11.0,      -3.0,      2719.0,      0.0,     -3.0),
        ( 0,  0,  0, -2,  1,      -4940.0,     -11.0,     -21.0,      2720.0,      0.0,     -9.0),
        (-1, -1,  0,  2,  0,       7350.0,       0.0,      -8.0,       -51.0,      0.0,      4.0),
        ( 2,  0,  0, -2,  1,       4065.0,       0.0,       6.0,     -2206.0,      0.0,      1.0),
        ( 1,  0,  0,  2,  0,       6579.0,       0.0,     -24.0,      -199.0,      0.0,      2.0),
        ( 0,  1,  2, -2,  1,       3579.0,       0.0,       5.0,     -1900.0,      0.0,      1.0),
        ( 1, -1,  0,  0,  0,       4725.0,       0.0,      -6.0,       -41.0,      0.0,      3.0),
        (-2,  0,  2,  0,  2,      -3075.0,       0.0,      -2.0,      1313.0,      0.0,     -1.0),
        ( 3,  0,  2,  0,  2,      -2904.0,       0.0,      15.0,      1233.0,      0.0,      7.0),
        ( 0, -1,  0,  2,  0,       4348.0,       0.0,     -10.0,       -81.0,      0.0,      2.0),
        ( 1, -1,  2,  0,  2,      -2878.0,       0.0,       8.0,      1232.0,      0.0,      4.0),
        ( 0,  0,  0,  1,  0,      -4230.0,       0.0,       5.0,       -20.0,      0.0,     -2.0),
        (-1, -1,  2,  2,  2,      -2819.0,       0.0,       7.0,      1207.0,      0.0,      3.0),
        (-1,  0,  2,  0,  0,      -4056.0,       0.0,       5.0,        40.0,      0.0,     -2.0),
        ( 0, -1,  2,  2,  2,      -2647.0,       0.0,      11.0,      1129.0,      0.0,      5.0),
        (-2,  0,  0,  0,  1,      -2294.0,       0.0,     -10.0,      1266.0,      0.0,     -4.0),
        ( 1,  1,  2,  0,  2,       2481.0,       0.0,      -7.0,     -1062.0,      0.0,     -3.0),
        ( 2,  0,  0,  0,  1,       2179.0,       0.0,      -2.0,     -1129.0,      0.0,     -2.0),
        (-1,  1,  0,  1,  0,       3276.0,       0.0,       1.0,        -9.0,      0.0,      0.0),
        ( 1,  1,  0,  0,  0,      -3389.0,       0.0,       5.0,        35.0,      0.0,     -2.0),
        ( 1,  0,  2,  0,  0,       3339.0,       0.0,     -13.0,      -107.0,      0.0,      1.0),
        (-1,  0,  2, -2,  1,      -1987.0,       0.0,      -6.0,      1073.0,      0.0,     -2.0),
        ( 1,  0,  0,  0,  2,      -1981.0,       0.0,       0.0,       854.0,      0.0,      0.0),
        (-1,  0,  0,  1,  0,       4026.0,       0.0,    -353.0,      -553.0,      0.0,   -139.0),
        ( 0,  0,  2,  1,  2,       1660.0,       0.0,      -5.0,      -710.0,      0.0,     -2.0),
        (-1,  0,  2,  4,  2,      -1521.0,       0.0,       9.0,       647.0,      0.0,      4.0),
        (-1,  1,  0,  1,  1,       1314.0,       0.0,       0.0,      -700.0,      0.0,      0.0),
        ( 0, -2,  2, -2,  1,      -1283.0,       0.0,       0.0,       672.0,      0.0,      0.0),
        ( 1,  0,  2,  2,  1,      -1331.0,       0.0,       8.0,       663.0,      0.0,      4.0),
        (-2,  0,  2,  2,  2,       1383.0,       0.0,      -2.0,      -594.0,      0.0,     -2.0),
        (-1,  0,  0,  0,  2,       1405.0,       0.0,       4.0,      -610.0,      0.0,      2.0),
        ( 1,  1,  2, -2,  2,       1290.0,       0.0,       0.0,      -556.0,      0.0,      0.0),
    ];

    let mut dp = 0.0;
    let mut de = 0.0;
    for &(nl, nlp, nf, nd, nom, sp, spt, cp, ce, cet, se) in XLS.iter().rev() {
        let arg = (nl as f64) * el
            + (nlp as f64) * elp
            + (nf as f64) * f
            + (nd as f64) * d
            + (nom as f64) * om;
        let (sarg, carg) = arg.sin_cos();
        dp += (sp + spt * t) * sarg + cp * carg;
        de += (ce + cet * t) * carg + se * sarg;
    }

    // Fixed planetary offset from SOFA iauNut00b (in 0.1 microarcseconds -> rad)
    let dpsi = dp * U2R - 0.000135 * ARCSEC_TO_RAD;
    let deps = de * U2R + 0.000388 * ARCSEC_TO_RAD;
    (dpsi, deps)
}
