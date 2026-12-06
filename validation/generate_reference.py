#!/usr/bin/env python3
"""Generate numerical reference datasets from Python Skyfield for skyfield-rs validation."""

import json
import math
from pathlib import Path
from skyfield.api import Loader, Star
from skyfield.data import iers

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_FILE = Path(__file__).resolve().parent / "reference_skyfield.json"

load = Loader(str(DATA_DIR))
ts = load.timescale(builtin=False)
with load.open("finals2000A.all") as f:
    iers.install_polar_motion_table(ts, iers.parse_x_y_dut1_from_finals_all(f))

eph = load("de440s.bsp")
earth = eph["earth"]
bodies = {
    "sun": eph["sun"],
    "moon": eph["moon"],
    "venus": eph["venus"],
    "mars": eph["mars barycenter"],
    "jupiter": eph["jupiter barycenter"],
    "saturn": eph["saturn barycenter"],
}

# Representative UT1 epochs spanning the entire 1850-2149 DE440s range
EPOCHS = [
    (1850, 1, 15, 0, 0, 0.0),
    (2012, 4, 1, 0, 0, 0.0),
    (2012, 6, 21, 12, 0, 0.0),
    (2027, 3, 20, 0, 0, 0.0),
    (2027, 7, 4, 18, 0, 0.0),
    (2149, 12, 15, 0, 0, 0.0),
]

# Representative navigation stars (Hipparcos J2000)
STARS = [
    {"name": "Polaris", "ra_h": 2.530301028, "dec_d": 89.26410944, "pm_ra_mas": 44.48, "pm_dec_mas": -11.85, "plx_mas": 7.54},
    {"name": "Sirius", "ra_h": 6.752481, "dec_d": -16.716116, "pm_ra_mas": -546.01, "pm_dec_mas": -1223.08, "plx_mas": 379.21},
    {"name": "Vega", "ra_h": 18.615649, "dec_d": 38.783689, "pm_ra_mas": 200.94, "pm_dec_mas": 286.23, "plx_mas": 130.23},
]

records = []
for y, m, d, hh, mm, ss in EPOCHS:
    t = ts.ut1(y, m, d, hh, mm, ss)
    gast_deg = float(t.gast) * 15.0

    # Raw barycentric positions (km) for SPK validation
    spk_vectors = {}
    for name, body in [("earth", earth), *bodies.items()]:
        pos = body.at(t).position.km
        vel = body.at(t).velocity.km_per_s
        spk_vectors[name] = {
            "pos_km": [float(pos[0]), float(pos[1]), float(pos[2])],
            "vel_km_s": [float(vel[0]), float(vel[1]), float(vel[2])],
        }

    # Apparent geocentric true-of-date coordinates
    apparent = {}
    for name, body in bodies.items():
        app = earth.at(t).observe(body).apparent()
        ra, dec, dist = app.radec(epoch="date")
        ra_deg = float(ra.hours) * 15.0
        dec_deg = float(dec.degrees)
        gha_deg = (gast_deg - ra_deg) % 360.0
        dist_km = float(dist.km)
        hp_arcmin = math.degrees(math.asin(6378.137 / dist_km)) * 60.0
        apparent[name] = {
            "ra_deg": ra_deg,
            "dec_deg": dec_deg,
            "gha_deg": gha_deg,
            "dist_km": dist_km,
            "hp_arcmin": hp_arcmin,
        }

    star_results = {}
    for s in STARS:
        star = Star(
            ra_hours=s["ra_h"],
            dec_degrees=s["dec_d"],
            ra_mas_per_year=s["pm_ra_mas"],
            dec_mas_per_year=s["pm_dec_mas"],
            parallax_mas=s["plx_mas"],
        )
        app = earth.at(t).observe(star).apparent()
        ra, dec, _ = app.radec(epoch="date")
        ra_deg = float(ra.hours) * 15.0
        sha_deg = (360.0 - ra_deg) % 360.0
        star_results[s["name"]] = {
            "ra_deg": ra_deg,
            "sha_deg": sha_deg,
            "dec_deg": float(dec.degrees),
        }

    records.append({
        "ut1": [y, m, d, hh, mm, ss],
        "jd_ut1": float(t.ut1),
        "jd_tt": float(t.tt),
        "jd_tdb": float(t.tdb),
        "delta_t": float(t.delta_t),
        "gast_deg": gast_deg,
        "spk_vectors": spk_vectors,
        "apparent": apparent,
        "stars": star_results,
    })

OUT_FILE.write_text(json.dumps({"epochs": records}, indent=2), encoding="utf-8")
print(f"Wrote {len(records)} reference epochs to {OUT_FILE}")
