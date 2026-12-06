//! Pure-Rust NAIF DAF / SPK Type 2 (Chebyshev polynomial) reader for JPL ephemerides (`de440s.bsp`).
//!
//! Thread-safe (`Send + Sync`) so multiple threads (e.g. via `rayon`) can evaluate states in parallel
//! with zero locking.

use crate::{AstroError, Result};
use crate::time::{JD_J2000, SECONDS_PER_DAY};
use std::path::Path;

/// Standard NAIF body IDs used in JPL DE440s.
pub mod naif {
    pub const SSB: i32 = 0;
    pub const MERCURY_BARYCENTER: i32 = 1;
    pub const VENUS_BARYCENTER: i32 = 2;
    pub const EARTH_MOON_BARYCENTER: i32 = 3;
    pub const MARS_BARYCENTER: i32 = 4;
    pub const JUPITER_BARYCENTER: i32 = 5;
    pub const SATURN_BARYCENTER: i32 = 6;
    pub const URANUS_BARYCENTER: i32 = 7;
    pub const NEPTUNE_BARYCENTER: i32 = 8;
    pub const PLUTO_BARYCENTER: i32 = 9;
    pub const SUN: i32 = 10;
    pub const MERCURY: i32 = 199;
    pub const VENUS: i32 = 299;
    pub const MOON: i32 = 301;
    pub const EARTH: i32 = 399;
}

/// 3D Cartesian state vector in ICRF/J2000 (position in km, velocity in km/s).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StateVector {
    pub pos_km: [f64; 3],
    pub vel_km_s: [f64; 3],
}

impl StateVector {
    pub const ZERO: Self = Self {
        pos_km: [0.0; 3],
        vel_km_s: [0.0; 3],
    };

    #[inline]
    pub fn add(self, other: Self) -> Self {
        Self {
            pos_km: [
                self.pos_km[0] + other.pos_km[0],
                self.pos_km[1] + other.pos_km[1],
                self.pos_km[2] + other.pos_km[2],
            ],
            vel_km_s: [
                self.vel_km_s[0] + other.vel_km_s[0],
                self.vel_km_s[1] + other.vel_km_s[1],
                self.vel_km_s[2] + other.vel_km_s[2],
            ],
        }
    }

    #[inline]
    pub fn sub(self, other: Self) -> Self {
        Self {
            pos_km: [
                self.pos_km[0] - other.pos_km[0],
                self.pos_km[1] - other.pos_km[1],
                self.pos_km[2] - other.pos_km[2],
            ],
            vel_km_s: [
                self.vel_km_s[0] - other.vel_km_s[0],
                self.vel_km_s[1] - other.vel_km_s[1],
                self.vel_km_s[2] - other.vel_km_s[2],
            ],
        }
    }
}

/// Metadata for one SPK Type 2 segment.
#[derive(Debug, Clone)]
pub struct SpkSegment {
    pub start_sec: f64,
    pub end_sec: f64,
    pub target: i32,
    pub center: i32,
    pub frame: i32,
    pub data_type: i32,
    /// 0-based f64 word index where segment data starts.
    start_word: usize,
    init_sec: f64,
    intlen_sec: f64,
    rsize: usize,
    n_records: usize,
    n_coeff: usize,
}

/// Loaded JPL SPK/BSP ephemeris kernel (immutable, `Send + Sync`).
#[derive(Debug)]
pub struct SpkKernel {
    words: Vec<f64>,
    segments: Vec<SpkSegment>,
}

impl SpkKernel {
    /// Load a binary SPK/BSP file (e.g., `de440s.bsp`) into memory.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let data = std::fs::read(path)?;
        Self::from_bytes(&data)
    }

    /// Parse an SPK/BSP kernel from raw bytes (useful for embedded mobile resources).
    pub fn from_bytes(data: &[u8]) -> Result<Self> {
        if data.len() < 1024 || !data.starts_with(b"DAF/SPK ") {
            return Err(AstroError::InvalidSpk(
                "Missing DAF/SPK header signature".into(),
            ));
        }

        let little_endian = match &data[88..96] {
            b"LTL-IEEE" => true,
            b"BIG-IEEE" => false,
            _ => true, // Default for modern JPL kernels
        };

        let read_i32 = |offset: usize| -> i32 {
            let b: [u8; 4] = data[offset..offset + 4].try_into().unwrap();
            if little_endian {
                i32::from_le_bytes(b)
            } else {
                i32::from_be_bytes(b)
            }
        };

        let read_f64 = |offset: usize| -> f64 {
            let b: [u8; 8] = data[offset..offset + 8].try_into().unwrap();
            if little_endian {
                f64::from_le_bytes(b)
            } else {
                f64::from_be_bytes(b)
            }
        };

        let nd = read_i32(8) as usize;
        let ni = read_i32(12) as usize;
        if nd != 2 || ni != 6 {
            return Err(AstroError::InvalidSpk(format!(
                "Unexpected DAF summary dimensions nd={nd}, ni={ni} (expected 2, 6)"
            )));
        }
        let fward = read_i32(76) as usize;

        // Convert entire file to f64 word array once for fast, aligned, zero-overhead reads.
        let n_words = data.len() / 8;
        let mut words = Vec::with_capacity(n_words);
        for i in 0..n_words {
            words.push(read_f64(i * 8));
        }

        let summary_bytes = nd * 8 + ni.div_ceil(2) * 8; // 40 bytes for SPK
        let mut segments = Vec::new();
        let mut rec = fward;

        while rec > 0 {
            let rec_off = (rec - 1) * 1024;
            if rec_off + 1024 > data.len() {
                return Err(AstroError::InvalidSpk("Summary record out of bounds".into()));
            }
            let next = read_f64(rec_off) as usize;
            let nsum = read_f64(rec_off + 16) as usize;

            for i in 0..nsum {
                let off = rec_off + 24 + i * summary_bytes;
                let start_sec = read_f64(off);
                let end_sec = read_f64(off + 8);
                let target = read_i32(off + 16);
                let center = read_i32(off + 20);
                let frame = read_i32(off + 24);
                let data_type = read_i32(off + 28);
                let start_idx = read_i32(off + 32) as usize; // 1-based
                let end_idx = read_i32(off + 36) as usize; // 1-based

                if data_type == 2 && end_idx >= 4 && end_idx <= words.len() {
                    let init_sec = words[end_idx - 4];
                    let intlen_sec = words[end_idx - 3];
                    let rsize = words[end_idx - 2] as usize;
                    let n_records = words[end_idx - 1] as usize;
                    let n_coeff = (rsize - 2) / 3;

                    segments.push(SpkSegment {
                        start_sec,
                        end_sec,
                        target,
                        center,
                        frame,
                        data_type,
                        start_word: start_idx - 1,
                        init_sec,
                        intlen_sec,
                        rsize,
                        n_records,
                        n_coeff,
                    });
                }
            }
            rec = next;
        }

        if segments.is_empty() {
            return Err(AstroError::InvalidSpk(
                "No SPK Type 2 segments found".into(),
            ));
        }

        Ok(Self { words, segments })
    }

    /// Return the list of loaded SPK segments.
    pub fn segments(&self) -> &[SpkSegment] {
        &self.segments
    }

    /// Valid Julian Date TDB range `[min_jd, max_jd]` covered by all segments.
    pub fn jd_range(&self) -> (f64, f64) {
        let mut min_sec = f64::NEG_INFINITY;
        let mut max_sec = f64::INFINITY;
        for s in &self.segments {
            if s.start_sec > min_sec {
                min_sec = s.start_sec;
            }
            if s.end_sec < max_sec {
                max_sec = s.end_sec;
            }
        }
        (
            JD_J2000 + min_sec / SECONDS_PER_DAY,
            JD_J2000 + max_sec / SECONDS_PER_DAY,
        )
    }

    /// Evaluate a single segment at `t_sec` (TDB seconds past J2000.0).
    #[inline]
    fn eval_segment(&self, seg: &SpkSegment, t_sec: f64) -> StateVector {
        let idx_f = ((t_sec - seg.init_sec) / seg.intlen_sec).floor();
        let idx = (idx_f as isize).clamp(0, (seg.n_records - 1) as isize) as usize;
        let base = seg.start_word + idx * seg.rsize;

        let mid = self.words[base];
        let radius = self.words[base + 1];
        let s = (t_sec - mid) / radius;
        let two_s = 2.0 * s;

        let n = seg.n_coeff;
        // Stack-allocated Chebyshev basis (DE440s uses n <= 16; support up to 32).
        let mut t_poly = [0.0_f64; 32];
        let mut dt_poly = [0.0_f64; 32];
        t_poly[0] = 1.0;
        dt_poly[0] = 0.0;
        if n > 1 {
            t_poly[1] = s;
            dt_poly[1] = 1.0;
            for j in 2..n {
                t_poly[j] = two_s * t_poly[j - 1] - t_poly[j - 2];
                dt_poly[j] = 2.0 * t_poly[j - 1] + two_s * dt_poly[j - 1] - dt_poly[j - 2];
            }
        }

        let mut pos_km = [0.0_f64; 3];
        let mut vel_km_s = [0.0_f64; 3];
        let inv_radius = 1.0 / radius;

        for axis in 0..3 {
            let coeffs = &self.words[base + 2 + axis * n..base + 2 + (axis + 1) * n];
            let mut p = 0.0;
            let mut v = 0.0;
            // Sum from highest degree down for better floating-point precision
            for j in (0..n).rev() {
                p += coeffs[j] * t_poly[j];
                v += coeffs[j] * dt_poly[j];
            }
            pos_km[axis] = p;
            vel_km_s[axis] = v * inv_radius;
        }

        StateVector { pos_km, vel_km_s }
    }

    /// Compute the Solar System Barycentric (SSB = 0) ICRF state vector of `target` at `jd_tdb`.
    pub fn barycentric_state(&self, target: i32, jd_tdb: f64) -> Result<StateVector> {
        let t_sec = (jd_tdb - JD_J2000) * SECONDS_PER_DAY;
        let mut cur = target;
        let mut total = StateVector::ZERO;
        let mut depth = 0;

        while cur != naif::SSB {
            depth += 1;
            if depth > 8 {
                return Err(AstroError::InvalidSpk(format!(
                    "Cyclic SPK chain for target {target}"
                )));
            }
            let seg = self
                .segments
                .iter()
                .find(|s| s.target == cur && t_sec >= s.start_sec - 1e-6 && t_sec <= s.end_sec + 1e-6)
                .ok_or(AstroError::SegmentNotFound {
                    target: cur,
                    center: naif::SSB,
                    jd_tdb,
                })?;
            total = total.add(self.eval_segment(seg, t_sec));
            cur = seg.center;
        }

        Ok(total)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn test_spk_matches_skyfield_reference() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let bsp_path = root.join("data/de440s.bsp");
        if !bsp_path.is_file() {
            return; // Skip if local data not fetched
        }
        let ref_path = root.join("validation/reference_skyfield.json");
        let ref_json: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(ref_path).unwrap()).unwrap();

        let kernel = SpkKernel::open(&bsp_path).unwrap();

        let body_map = [
            ("earth", naif::EARTH),
            ("sun", naif::SUN),
            ("moon", naif::MOON),
            ("venus", naif::VENUS),
            ("mars", naif::MARS_BARYCENTER),
            ("jupiter", naif::JUPITER_BARYCENTER),
            ("saturn", naif::SATURN_BARYCENTER),
        ];

        for epoch in ref_json["epochs"].as_array().unwrap() {
            let jd_tdb = epoch["jd_tdb"].as_f64().unwrap();
            for (name, id) in body_map {
                let expected = &epoch["spk_vectors"][name];
                let exp_pos = expected["pos_km"].as_array().unwrap();
                let exp_vel = expected["vel_km_s"].as_array().unwrap();

                let state = kernel.barycentric_state(id, jd_tdb).unwrap();
                for axis in 0..3 {
                    let dp = (state.pos_km[axis] - exp_pos[axis].as_f64().unwrap()).abs();
                    let dv = (state.vel_km_s[axis] - exp_vel[axis].as_f64().unwrap()).abs();
                    assert!(
                        dp < 1e-3,
                        "Position mismatch for {name} at JD {jd_tdb} axis {axis}: diff={dp} km"
                    );
                    assert!(
                        dv < 1e-8,
                        "Velocity mismatch for {name} at JD {jd_tdb} axis {axis}: diff={dv} km/s"
                    );
                }
            }
        }
    }
}
