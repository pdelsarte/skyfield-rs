# skyfield-rs

Pure-Rust, multithreaded (`rayon`) high-precision astronomy library designed to reproduce Python [Skyfield](https://rhodesmill.org/skyfield/) calculations for JPL SPK/BSP ephemerides (`de440s.bsp`), IERS Earth orientation (`finals2000A.all`), IAU 2006/2000A precession-nutation, apparent positions, stars, and nautical almanac phenomena.

## Modules

- `spk`: Pure-Rust NAIF DAF / SPK Type 2 (Chebyshev) reader for JPL ephemerides (`de440s.bsp`).
- `time`: Julian Dates, TT, TDB, UTC, UT1 (`finals2000A.all`), ERA, GMST/GAST.
- `frames`: IAU 2006 precession, IAU 2000A nutation (with fast interpolated grid), frame bias, obliquity.
- `astrometry`: Light-time iteration, stellar aberration, gravitational light deflection, apparent RA/Dec, GHA, parallax, semi-diameter.
- `stars`: Hipparcos star propagation (proper motion, parallax, radial velocity) and apparent coordinates.
- `almanac`: Parallelized (`rayon`) daily/yearly ephemeris generation, meridian transits, rise/set/twilight, moon phases.

## Setup (Local Ephemeris Data)

Large ephemeris files (`de440s.bsp`, `finals2000A.all`) are excluded from Git. Run:

```sh
./scripts/setup_data.sh
```

## Validation against Skyfield (Python)

Reference datasets generated with Python Skyfield (years 1850, 2012, 2027, 2149) are verified by:

```sh
cargo test
```
