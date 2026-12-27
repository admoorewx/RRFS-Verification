"""Build the model's BUFKIT station map (profile paths.station_map; RRFS: config/bufkit_station_map.csv):
RAOB (config/stations.csv) -> the model's BUFR sounding point.

Usage:
  python scripts/bufkit/build_station_map.py [--cycle 2026120100] [--catalog CSV]

Streams one BUFR sounding tarball from the model archive (not saved), decodes the header of every station file
(STNM, RPID, lat, lon, model terrain elevation) into data/raw/bufkit/aws/catalog/catalog_CYCLE.csv,
then maps each RAOB to its nearest BUFR point (+ up to 2 spares within 30 km).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bufr_station import CATALOG_DIR, STATION_MAP, build_station_map, catalog_from_tar  # noqa: E402
from datetime import datetime  # noqa: E402

from common import model as M  # noqa: E402
from common.config import load_config, project_path  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cycle", default="2026120100", help="YYYYMMDDHH of the tarball used for the catalog")
    ap.add_argument("--catalog", default=None, help="existing catalog CSV (skip download)")
    args = ap.parse_args()
    cfg = load_config()
    CATALOG_DIR.mkdir(parents=True, exist_ok=True)
    cat_path = Path(args.catalog) if args.catalog else CATALOG_DIR / f"catalog_{args.cycle}.csv"
    if not cat_path.exists():
        c = args.cycle
        url = M.bufkit_tar_url(cfg["model"], datetime.strptime(c, "%Y%m%d%H"))
        print("streaming", url)
        with requests.get(url, stream=True, timeout=120) as r:
            r.raise_for_status()
            r.raw.decode_content = False
            cat = catalog_from_tar(r.raw)
        cat.to_csv(cat_path, index=False)
    cat = pd.read_csv(cat_path, dtype={"fid": str})
    st = pd.read_csv(project_path(cfg["stations_file"]))
    m = build_station_map(st, cat)
    m["catalog"] = cat_path.name
    STATION_MAP.parent.mkdir(parents=True, exist_ok=True)
    m.to_csv(STATION_MAP, index=False)
    p = m[m.role == "primary"]
    print(f"{len(st)} stations -> {len(p)} primaries, {len(m)} ids kept")
    print(p.map_quality.value_counts().to_string())
    print(p[p.map_quality != "good"][["icao", "wmo", "bufr_id", "bufr_rpid", "dist_km", "dz_m", "map_quality"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
