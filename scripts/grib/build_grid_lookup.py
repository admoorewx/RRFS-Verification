#!/usr/bin/env python
"""Step 1: model grid geometry and station -> 4-surrounding-gridpoint lookup.

Reads the grid definition and the model terrain (HGT:surface) from one 2-D (sfc) file in the model archive
(byte-range fetch of one message only), checks the pyproj projection against ecCodes'
own lat/lon, checks the wind-rotation formula numerically, and writes

  data/processed/grib/grid/grid_meta.json      grid keys + projection checks
  data/processed/grib/grid/terrain.npy         (Nj, Ni) float32 model terrain [m]
  data/processed/grib/grid/lat.npy, lon.npy    (Nj, Ni) float32
  data/processed/grib/station_gridpoints.csv   lookup table (5 rows per station)

Usage:
  python scripts/grib/build_grid_lookup.py [--ref-cycle 2026120100] [--stations config/stations.csv]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.config import load_config, project_path  # noqa: E402
from common import grib_http as ra  # noqa: E402
from common import model as M  # noqa: E402
from common.lcc_grid import Grid, grid_params_from_gid, station_lookup  # noqa: E402

DEV_STATIONS = pd.DataFrame([
    dict(icao="OUN", wmo=72357, name="Norman OK", lat=35.1811, lon=-97.4378, elev_m=357),
    dict(icao="LBF", wmo=72562, name="North Platte NE", lat=41.134, lon=-100.700, elev_m=847),
    dict(icao="SLC", wmo=72572, name="Salt Lake City UT", lat=40.7722, lon=-111.9550, elev_m=1288),
    dict(icao="MPX", wmo=72649, name="Chanhassen MN", lat=44.8489, lon=-93.5656, elev_m=287),
])


def load_stations(cfg, path_override=None) -> tuple[pd.DataFrame, str]:
    path = project_path(path_override or cfg["stations_file"])
    ready = project_path("config/stations.READY")
    if path_override or ready.exists():
        st = pd.read_csv(path)
        src = str(path)
    else:
        st = DEV_STATIONS.copy()
        src = "DEV_STATIONS (config/stations.READY not present)"
    st = st.dropna(subset=["lat", "lon"]).reset_index(drop=True)
    return st, src


def station_hash(st: pd.DataFrame) -> str:
    key = st[["icao", "wmo", "lat", "lon"]].round(4).to_csv(index=False)
    return hashlib.sha1(key.encode()).hexdigest()[:10]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-cycle", default="2026120100", help="YYYYMMDDHH of reference file")
    ap.add_argument("--stations", default=None)
    args = ap.parse_args()
    cfg = load_config()
    gcfg = cfg["grib"]
    out = project_path(gcfg["out_dir"])
    gdir = out / "grid"
    gdir.mkdir(parents=True, exist_ok=True)

    import eccodes
    init = datetime.strptime(args.ref_cycle, "%Y%m%d%H")
    url = M.grib_url(cfg["model"], init, 0, "sfc")
    msgs, how = ra.get_index(url)
    sf = cfg["model"]["grib"]["sfc_fields"]          # [var, level, kind] per field
    hgt = [m for m in msgs if m.var == sf["zsfc"][0] and m.level == sf["zsfc"][1]][0]
    u10 = [m for m in msgs if m.var == sf["u10"][0] and m.level == sf["u10"][1]][0]
    data = ra.fetch_messages(url, [hgt, u10])

    gid = eccodes.codes_new_from_message(data[hgt.num])
    p = grid_params_from_gid(gid)
    lat_ec = eccodes.codes_get_array(gid, "latitudes").reshape(p["Nj"], p["Ni"]).astype(np.float32)
    lon_ec = eccodes.codes_get_array(gid, "longitudes").reshape(p["Nj"], p["Ni"])
    lon_ec = (((lon_ec + 180) % 360) - 180).astype(np.float32)
    terrain = eccodes.codes_get_values(gid).reshape(p["Nj"], p["Ni"]).astype(np.float32)
    eccodes.codes_release(gid)
    gid = eccodes.codes_new_from_message(data[u10.num])
    p_u10 = grid_params_from_gid(gid)
    eccodes.codes_release(gid)

    bad = M.grid_mismatches(cfg["model"], p)
    if bad:
        raise SystemExit(f"GRIB grid does not match the profile's grid block: {bad}")
    grid = Grid(p)
    # --- projection check: pyproj lat/lon at every 50th point vs ecCodes
    jj, ii = np.mgrid[0:p["Nj"]:50, 0:p["Ni"]:50]
    plat, plon = grid.latlon(ii, jj)
    dlat = np.abs(plat - lat_ec[jj, ii]).max()
    dlon = np.abs(((plon - lon_ec[jj, ii] + 180) % 360) - 180).max()
    # --- rotation check: grid +y direction vs true north, numerically via pyproj
    test_lon = np.array([-125., -110., -97.5, -85., -70.])
    test_lat = np.array([40., 35., 40., 30., 45.])
    fi, fj = grid.ij(test_lat, test_lon)
    la2, lo2 = grid.latlon(fi, fj + 0.01)
    # bearing of grid +y
    y = np.sin(np.deg2rad(lo2 - test_lon)) * np.cos(np.deg2rad(la2))
    x = (np.cos(np.deg2rad(test_lat)) * np.sin(np.deg2rad(la2)) -
         np.sin(np.deg2rad(test_lat)) * np.cos(np.deg2rad(la2)) * np.cos(np.deg2rad(lo2 - test_lon)))
    bearing = np.rad2deg(np.arctan2(y, x))
    formula = np.rad2deg(grid.rot_angle(test_lon))
    meta = dict(ref_file=url, index_mode=how, grid=p, grid_uv_rel_10m=p_u10["uv_rel"],
                cone_n=float(grid.cone), x0=float(grid.x0), y0=float(grid.y0),
                proj4=grid.proj.srs,
                max_abs_dlat_pyproj_vs_eccodes=float(dlat), max_abs_dlon_pyproj_vs_eccodes=float(dlon),
                rotation_check=dict(lon=test_lon.tolist(), lat=test_lat.tolist(),
                                    bearing_of_grid_y_deg=np.round(bearing, 4).tolist(),
                                    formula_angle_deg=np.round(formula, 4).tolist()),
                terrain_min=float(np.nanmin(terrain)), terrain_max=float(np.nanmax(terrain)))
    (gdir / "grid_meta.json").write_text(json.dumps(meta, indent=2, default=str))
    np.save(gdir / "terrain.npy", terrain)
    np.save(gdir / "lat.npy", lat_ec)
    np.save(gdir / "lon.npy", lon_ec)
    print(json.dumps({k: v for k, v in meta.items() if k != "grid"}, indent=1, default=str))

    st, src = load_stations(cfg, args.stations)
    lk = station_lookup(grid, st, terrain, gcfg["halo_half_width"])
    lk.insert(0, "station_set_hash", station_hash(st))
    lk.to_csv(out / "station_gridpoints.csv", index=False, float_format="%.6f")
    # registry of station sets, so the extractor only redoes pairs when stations are ADDED
    reg_p = gdir / "station_sets.json"
    reg = json.loads(reg_p.read_text()) if reg_p.exists() else {}
    reg[station_hash(st)] = sorted(lk.loc[lk.in_domain, "icao"].unique().tolist())
    reg_p.write_text(json.dumps(reg, indent=1))
    print(f"stations from {src}: {len(st)}; out of domain: "
          f"{sorted(lk.loc[~lk.in_domain, 'icao'].unique())}")
    print(lk[lk.point != "interp"].groupby("icao").dist_km.agg(["min", "max"]).round(2))


if __name__ == "__main__":
    main()
