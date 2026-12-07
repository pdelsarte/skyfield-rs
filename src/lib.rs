//! Pure-Rust high-precision astronomy engine compatible with Python Skyfield,
//! parallelized with [`rayon`].

pub mod error;
pub mod spk;
pub mod time;
pub mod frames;
pub mod astrometry;
pub mod stars;
pub mod almanac;
pub mod phenomena;
pub mod topocentric;
pub mod events;

pub use error::{AstroError, Result};
