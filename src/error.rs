use thiserror::Error;

#[derive(Debug, Error)]
pub enum AstroError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("Invalid DAF/SPK file: {0}")]
    InvalidSpk(String),

    #[error("Segment not found for target={target}, center={center} at JD TDB={jd_tdb}")]
    SegmentNotFound {
        target: i32,
        center: i32,
        jd_tdb: f64,
    },

    #[error("Epoch out of range: {0}")]
    OutOfRange(String),

    #[error("Invalid EOP/finals2000A data: {0}")]
    InvalidEop(String),
}

pub type Result<T> = std::result::Result<T, AstroError>;
