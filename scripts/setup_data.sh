#!/usr/bin/env bash
set -euo pipefail

# Fetches or copies local JPL DE440s and IERS finals2000A.all data files (kept out of Git).
DATA_DIR="$(cd "$(dirname "$0")/.." && pwd)/data"
mkdir -p "$DATA_DIR"

LEGACY_DIR="$HOME/Documents/Test_skyfied"

if [ ! -f "$DATA_DIR/de440s.bsp" ]; then
  if [ -f "$LEGACY_DIR/de440s.bsp" ]; then
    echo "Copying de440s.bsp from $LEGACY_DIR..."
    cp "$LEGACY_DIR/de440s.bsp" "$DATA_DIR/de440s.bsp"
  else
    echo "Downloading de440s.bsp from NASA NAIF..."
    curl -L --fail -o "$DATA_DIR/de440s.bsp" \
      "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp"
  fi
fi

if [ ! -f "$DATA_DIR/finals2000A.all" ]; then
  if [ -f "$LEGACY_DIR/finals2000A.all" ]; then
    echo "Copying finals2000A.all from $LEGACY_DIR..."
    cp "$LEGACY_DIR/finals2000A.all" "$DATA_DIR/finals2000A.all"
  else
    echo "Downloading finals2000A.all from IERS..."
    curl -L --fail -o "$DATA_DIR/finals2000A.all" \
      "https://datacenter.iers.org/data/9/finals2000A.all"
  fi
fi

echo "Data ready in $DATA_DIR"
