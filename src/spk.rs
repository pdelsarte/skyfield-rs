//! NAIF DAF / SPK Type 2 (Chebyshev polynomial) reader for JPL ephemerides (`de440s.bsp`).
//!
//! Full implementation is delivered in Milestone 1 (Jalon 1).

use crate::{AstroError, Result};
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
    pub const MOON: i32 = 301;
    pub const EARTH: i32 = 399;
}

/// 3D Cartesian state vector (position in km, velocity in km/day).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StateVector {
    pub position_km: [f64; 3],
    pub velocity_km_per_day: [f64; 3],
}

/// Handle to a loaded JPL SPK/BSP ephemeris kernel.
#[derive(Debug)]
pub struct SpkKernel {
    _data: Vec<u8>,
}

impl SpkKernel {
    /// Load a binary SPK/BSP file (e.g., `de440s.bsp`) into memory.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let data = std::fs::read(path)?;
        if data.len() < 1024 || !data.starts_with(b"DAF/SPK ") {
            return Err(AstroError::InvalidSpk(
                "Missing DAF/SPK header signature".into(),
            ));
        }
        Ok(Self { _data: data })
    }
}
