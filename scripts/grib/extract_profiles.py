#!/usr/bin/env python
"""Steps 2-4: stream RRFS 3-km GRIB2 messages from AWS by byte range and extract the
4 grid points surrounding each RAOB site, plus a bilinear "interp" point and halo patches.

For each (cycle, lead):
  prslev: HGT, TMP, SPFH, UGRD, VGRD on 1000..100 hPa (37 levels)  -> ~245 MB fetched
  2dfld : PRES/HGT sfc, 2 m TMP/DPT/SPFH, 10 m U/V, REFC, MAXREF(1 km, 1-h max),
          PRATE, APCP (1 h), CAPE/CIN (sfc, 90-0 mb, 255-0 mb), PWAT, HPBL   -> ~25 MB
Messages are decoded in memory (never written to disk). Winds are rotated from
grid-relative to earth-relative (uvRelativeToGrid=1, D-304).

Outputs (under data/processed/grib/):
  profiles/valid_month=YYYY-MM/prof_<init>_f<lead>.parquet   one row per station/point/level
  surface/valid_month=YYYY-MM/sfc_<init>_f<lead>.parquet     one row per station/point (+halo stats)
  halo/valid_month=YYYY-MM/halo_<init>_f<lead>.nc            41x41 patches, 3D + 2D (D-305)
  manifest.csv                                               one line per attempted pair (resumable)

Usage:
  python scripts/grib/extract_profiles.py --plan                     # list pairs, show status counts
  python scripts/grib/extract_profiles.py --one 2026120100 12        # one pair (testing)
  python scripts/grib/extract_profiles.py --run [--limit N] [--retry-missing] [--force]
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.config import load_config, project_path, period, parse_utc  # noqa: E402
from common import rrfs_aws as ra  # noqa: E402
from common.rrfs_grid import Grid, dewpoint_from_q, haversine_km  # noqa: E402

SOURCE = "grib3km"
MANIFEST_FIELDS = ["init_time", "lead_h", "valid_time", "status", "station_set_hash", "n_stations",
                   "prs_index", "sfc_index", "n_prs_msgs", "n_sfc_msgs", "bytes", "seconds",
                   "finished_utc", "message"]
POINTS = ["c00", "c10", "c01", "c11"]

# 2D field spec: name -> (var, level, time-kind) ; kind: inst | max1h | acc1h
SFC_SPEC = {
    "psfc": ("PRES", "surface", "inst"),
    "zsfc": ("HGT", "surface", "inst"),
    "t2m": ("TMP", "2 m above ground", "inst"),
    "td2m": ("DPT", "2 m above ground", "inst"),
    "q2m": ("SPFH", "2 m above ground", "inst"),
    "u10": ("UGRD", "10 m above ground", "inst"),
    "v10": ("VGRD", "10 m above ground", "inst"),
    "refc": ("REFC", "entire atmosphere (considered as a single layer)", "inst"),
    "maxref1km": ("MAXREF", "1000 m above ground", "max1h"),
    "prate": ("PRATE", "surface", "inst"),
    "apcp1h": ("APCP", "surface", "acc1h"),
    "sbcape": ("CAPE", "surface", "inst"),
    "sbcin": ("CIN", "surface", "inst"),
    "mlcape": ("CAPE", "90-0 mb above ground", "inst"),
    "mlcin": ("CIN", "90-0 mb above ground", "inst"),
    "mucape": ("CAPE", "255-0 mb above ground", "inst"),
    "mucin": ("CIN", "255-0 mb above ground", "inst"),
    "pwat": ("PWAT", "entire atmosphere (considered as a single layer)", "inst"),
    "hpbl": ("HPBL", "surface", "inst"),
}
HALO_STAT_FIELDS = ["refc", "maxref1km", "prate", "apcp1h"]


def ftime_str(lead: int, kind: str) -> str:
    if kind == "inst":
        return "anl" if lead == 0 else f"{lead} hour fcst"
    if lead == 0:
        return "__none__"
    if kind == "max1h":
        return f"{lead-1}-{lead} hour max fcst"
    if kind == "acc1h":
        return f"{lead-1}-{lead} hour acc fcst"
    raise ValueError(kind)


# ----------------------------------------------------------------------------- context
class Ctx:
    """Static per-run context (grid, stations, index arrays). Built once per worker."""

    def __init__(self, cfg):
        self.cfg = cfg
        g = cfg["grib"]
        self.out = project_path(g["out_dir"])
        self.url = cfg["model"]["aws_url"]
        self.H = int(g["halo_half_width"])
        self.radii = list(g["halo_radii_km"])
        self.levels = [float(p) for p in range(int(g["pressure_bottom_hpa"]), int(g["pressure_top_hpa"]) - 1, -25)]
        self.prs_vars = list(g["prslev_vars"])
        self.http_workers = int(g["workers_http"])
        import json
        meta = json.loads((self.out / "grid" / "grid_meta.json").read_text())
        self.grid = Grid(meta["grid"])
        lk = pd.read_csv(self.out / "station_gridpoints.csv")
        lk = lk[lk.in_domain]
        self.station_hash = str(lk.station_set_hash.iloc[0])
        st = lk[lk.point == "c00"].reset_index(drop=True)
        self.st = st
        self.S = len(st)
        cor = lk[lk.point.isin(POINTS)].copy()
        cor["pidx"] = cor.point.map({p: k for k, p in enumerate(POINTS)})
        cor = cor.sort_values(["icao", "pidx"])
        order = {ic: k for k, ic in enumerate(st.icao)}
        cor["sidx"] = cor.icao.map(order)
        cor = cor.sort_values(["sidx", "pidx"])
        self.ci = cor.grid_i.values.astype(int).reshape(self.S, 4)
        self.cj = cor.grid_j.values.astype(int).reshape(self.S, 4)
        self.w = cor.weight.values.reshape(self.S, 4).astype(np.float64)
        self.c_lat = cor.model_lat.values.reshape(self.S, 4)
        self.c_lon = cor.model_lon.values.reshape(self.S, 4)
        self.c_near = cor.is_nearest.values.reshape(self.S, 4).astype(bool)
        a = self.grid.rot_angle(self.c_lon)
        self.c_cos, self.c_sin = np.cos(a), np.sin(a)
        # halo index arrays into a NaN-padded field
        H = self.H
        off = np.arange(-H, H + 1)
        self.hj = (st.halo_cj.values[:, None, None] + off[None, :, None] + H) * np.ones((1, 1, 2 * H + 1), int)
        self.hi = (st.halo_ci.values[:, None, None] + off[None, None, :] + H) * np.ones((1, 2 * H + 1, 1), int)
        lat = np.load(self.out / "grid" / "lat.npy")
        lon = np.load(self.out / "grid" / "lon.npy")
        self.h_lat = self.pad(lat)[self.hj, self.hi]
        self.h_lon = self.pad(lon)[self.hj, self.hi]
        ha = self.grid.rot_angle(np.nan_to_num(self.h_lon))
        self.h_cos, self.h_sin = np.cos(ha), np.sin(ha)
        self.h_dist = haversine_km(st.stn_lat.values[:, None, None], st.stn_lon.values[:, None, None],
                                   self.h_lat, self.h_lon)

    def pad(self, f):
        H = self.H
        return np.pad(f.astype(np.float32), H, mode="constant", constant_values=np.nan)

    def corners(self, f):
        return f[self.cj, self.ci]  # (S,4)

    def halo(self, f):
        return self.pad(f)[self.hj, self.hi]  # (S, 2H+1, 2H+1)


# ----------------------------------------------------------------------------- planning
def plan_pairs(cfg) -> pd.DataFrame:
    g = cfg["grib"]
    start, end = period(cfg)
    leads = [int(x) for x in cfg["model"]["leads_grib"]]
    valid = []
    t = start.replace(minute=0, second=0, microsecond=0)
    while t <= end:
        if t.hour in g["valid_hours"]:
            valid.append(t)
        t += timedelta(hours=1)
    extra = project_path(g.get("extra_valid_times_file") or "config/__none__")
    n_extra = 0
    if extra.exists():
        ev = pd.read_csv(extra)
        for s in ev["valid_time"].astype(str):
            v = parse_utc(s)
            if start <= v <= end and v not in valid:
                valid.append(v)
                n_extra += 1
    rows = []
    for v in valid:
        for L in leads:
            init = v - timedelta(hours=L)
            if L > 18 and init.hour % 6 != 0:
                continue  # hourly cycles only run to f018
            rows.append(dict(init_time=init, lead_h=L, valid_time=v))
    df = pd.DataFrame(rows).drop_duplicates(["init_time", "lead_h"])
    df = df.sort_values(["init_time", "lead_h"]).reset_index(drop=True)  # oldest first (D-306)
    df.attrs["n_extra"] = n_extra
    return df


def read_manifest(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame(columns=MANIFEST_FIELDS)
    m = pd.read_csv(path, dtype=str)
    # last attempt wins
    return m.drop_duplicates(["init_time", "lead_h"], keep="last")


def append_manifest(path: Path, row: dict):
    new = not path.exists()
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MANIFEST_FIELDS)
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in MANIFEST_FIELDS})


# ----------------------------------------------------------------------------- one pair
_CTX = None


def _ctx(cfg):
    global _CTX
    if _CTX is None:
        _CTX = Ctx(cfg)
    return _CTX


def _paths(out: Path, init: datetime, lead: int, valid: datetime):
    vm = f"valid_month={valid:%Y-%m}"
    tag = f"{init:%Y%m%d%H}_f{lead:03d}"
    return (out / "profiles" / vm / f"prof_{tag}.parquet",
            out / "surface" / vm / f"sfc_{tag}.parquet",
            out / "halo" / vm / f"halo_{tag}.nc")


def process_pair(cfg, init: datetime, lead: int, write_halo: bool = True) -> dict:
    t0 = time.time()
    C = _ctx(cfg)
    valid = init + timedelta(hours=lead)
    res = dict(init_time=init.strftime("%Y-%m-%dT%H:%MZ"), lead_h=lead,
               valid_time=valid.strftime("%Y-%m-%dT%H:%MZ"), station_set_hash=C.station_hash,
               n_stations=C.S)
    idx_cache = C.out / "idx_cache"
    prs_url = f"{C.url}/{ra.rrfs_key(init, lead, 'prslev')}"
    sfc_url = f"{C.url}/{ra.rrfs_key(init, lead, '2dfld')}"
    pi = ra.get_index(prs_url, cache_dir=str(idx_cache))
    si = ra.get_index(sfc_url, cache_dir=str(idx_cache))
    if pi is None or si is None:
        res.update(status="missing", message=f"prslev={'ok' if pi else 'absent'} 2dfld={'ok' if si else 'absent'}",
                   seconds=round(time.time() - t0, 1))
        return res
    (pmsgs, phow), (smsgs, show) = pi, si
    res.update(prs_index=phow, sfc_index=show)

    # ---- select messages
    inst = ftime_str(lead, "inst")
    lv = set(C.levels)
    psel = {}
    for m in pmsgs:
        if m.var in C.prs_vars and m.level.endswith(" mb") and m.ftime == inst:
            p = float(m.level.split()[0])
            if p in lv:
                psel[(m.var, p)] = m
    missing = [(v, p) for v in C.prs_vars for p in C.levels if (v, p) not in psel]
    if missing:
        res.update(status="error", message=f"prslev missing {len(missing)} msgs e.g. {missing[:3]}",
                   seconds=round(time.time() - t0, 1))
        return res
    ssel = {}
    for name, (var, lev, kind) in SFC_SPEC.items():
        ft = ftime_str(lead, kind)
        cand = [m for m in smsgs if m.var == var and m.level == lev and m.ftime == ft]
        if cand:
            ssel[name] = cand[0]
    sfc_missing = [n for n in SFC_SPEC if n not in ssel]
    for need in ("psfc", "zsfc"):
        if need not in ssel:
            res.update(status="error", message=f"2dfld missing {need}", seconds=round(time.time() - t0, 1))
            return res
    res.update(n_prs_msgs=len(psel), n_sfc_msgs=len(ssel))

    # ---- fetch (in memory)
    pdata = ra.fetch_messages(prs_url, list(psel.values()), workers=C.http_workers)
    sdata = ra.fetch_messages(sfc_url, list(ssel.values()), workers=C.http_workers)
    res["bytes"] = sum(len(b) for b in pdata.values()) + sum(len(b) for b in sdata.values())

    # ---- decode 2D
    S, H = C.S, C.H
    sc, sh = {}, {}
    uvflags = set()
    for name, m in ssel.items():
        f, meta = ra.decode(sdata.pop(m.num))
        if name in ("u10", "v10"):
            uvflags.add(meta["uvRelativeToGrid"])
        sc[name] = C.corners(f)
        sh[name] = C.halo(f)
    del sdata
    for name in sfc_missing:
        sc[name] = np.full((S, 4), np.nan, np.float32)
        sh[name] = np.full((S, 2 * H + 1, 2 * H + 1), np.nan, np.float32)
    if uvflags == {1}:
        sc["u10"], sc["v10"] = C.c_cos * sc["u10"] + C.c_sin * sc["v10"], -C.c_sin * sc["u10"] + C.c_cos * sc["v10"]
        sh["u10"], sh["v10"] = C.h_cos * sh["u10"] + C.h_sin * sh["v10"], -C.h_sin * sh["u10"] + C.h_cos * sh["v10"]
    elif uvflags and uvflags != {0}:
        raise RuntimeError(f"mixed uvRelativeToGrid flags {uvflags}")

    # ---- decode 3D
    NL = len(C.levels)
    pc = {v: np.empty((NL, S, 4), np.float32) for v in C.prs_vars}
    ph = {v: np.empty((NL, S, 2 * H + 1, 2 * H + 1), np.float32) for v in C.prs_vars} if write_halo else None
    uvflags = set()
    for (v, p), m in psel.items():
        k = C.levels.index(p)
        f, meta = ra.decode(pdata.pop(m.num))
        if v in ("UGRD", "VGRD"):
            uvflags.add(meta["uvRelativeToGrid"])
        pc[v][k] = C.corners(f)
        if write_halo:
            ph[v][k] = C.halo(f)
    del pdata
    if uvflags == {1}:
        u, vv = pc["UGRD"], pc["VGRD"]
        pc["UGRD"], pc["VGRD"] = C.c_cos * u + C.c_sin * vv, -C.c_sin * u + C.c_cos * vv
        if write_halo:
            u, vv = ph["UGRD"], ph["VGRD"]
            ph["UGRD"], ph["VGRD"] = C.h_cos * u + C.h_sin * vv, -C.h_sin * u + C.h_cos * vv
    elif uvflags != {0}:
        raise RuntimeError(f"unexpected uvRelativeToGrid flags {uvflags}")
    res["uv_rotated"] = uvflags == {1}

    # ---- build tables
    prof = build_profiles(C, init, valid, lead, pc, sc)
    sfc = build_surface(C, init, valid, lead, sc, sh)
    p_prof, p_sfc, p_halo = _paths(C.out, init, lead, valid)
    for pth, df in ((p_prof, prof), (p_sfc, sfc)):
        pth.parent.mkdir(parents=True, exist_ok=True)
        tmp = pth.with_suffix(".tmp")
        df.to_parquet(tmp, index=False, compression="zstd")
        os.replace(tmp, pth)
    if write_halo:
        write_halo_nc(C, p_halo, init, valid, lead, ph, sh)
    res.update(status="done", seconds=round(time.time() - t0, 1),
               message=("missing 2D: " + ",".join(sfc_missing)) if sfc_missing else "")
    return res


def _interp(w, a):
    """a (..., S, 4) -> (..., S) bilinear with weights w (S,4)."""
    return np.einsum("...sk,sk->...s", a.astype(np.float64), w).astype(np.float32)


def build_profiles(C: Ctx, init, valid, lead, pc, sc) -> pd.DataFrame:
    NL, S = len(C.levels), C.S
    P = 5
    # (NL, S, 5): 4 corners + interp
    def ext(a):
        return np.concatenate([a, _interp(C.w, a)[..., None]], axis=-1)
    u, v = ext(pc["UGRD"]), ext(pc["VGRD"])  # already earth-relative at corners
    z = ext(pc["HGT"])
    t = ext(pc["TMP"]) - 273.15
    q = ext(pc["SPFH"])
    psfc = np.concatenate([sc["psfc"], _interp(C.w, sc["psfc"])[:, None]], axis=-1) / 100.0  # (S,5)
    zsfc = np.concatenate([sc["zsfc"], _interp(C.w, sc["zsfc"])[:, None]], axis=-1)
    pres = np.array(C.levels, np.float32)[:, None, None] * np.ones((1, S, P), np.float32)
    td = dewpoint_from_q(q, pres)
    gi = np.concatenate([C.ci, C.st.frac_i.values[:, None]], axis=1)
    gj = np.concatenate([C.cj, C.st.frac_j.values[:, None]], axis=1)
    mlat = np.concatenate([C.c_lat, C.st.stn_lat.values[:, None]], axis=1)
    mlon = np.concatenate([C.c_lon, C.st.stn_lon.values[:, None]], axis=1)
    near = np.concatenate([C.c_near, np.zeros((S, 1), bool)], axis=1)
    pts = np.array(POINTS + ["interp"])
    bc = lambda a: np.broadcast_to(a, (NL, S, P)).ravel()
    n = NL * S * P
    df = pd.DataFrame({
        "wmo": bc(C.st.wmo.values[None, :, None]).astype(np.int32),
        "icao": bc(C.st.icao.values[None, :, None]),
        "init_time": pd.Timestamp(init).tz_convert("UTC") if init.tzinfo else pd.Timestamp(init, tz="UTC"),
        "valid_time": pd.Timestamp(valid).tz_convert("UTC") if valid.tzinfo else pd.Timestamp(valid, tz="UTC"),
        "lead_h": np.full(n, lead, np.int16),
        "source": SOURCE,
        "point": bc(pts[None, None, :]),
        "is_nearest": bc(near[None]),
        "grid_i": bc(gi[None]).astype(np.float32),
        "grid_j": bc(gj[None]).astype(np.float32),
        "model_lat": bc(mlat[None]).astype(np.float32),
        "model_lon": bc(mlon[None]).astype(np.float32),
        "model_elev_m": bc(zsfc[None]).astype(np.float32),
        "sfc_pres_hpa": bc(psfc[None]).astype(np.float32),
        "pres_hpa": pres.ravel(),
        "hght_msl_m": z.ravel(),
        "hght_agl_m": (z - zsfc[None]).ravel().astype(np.float32),
        "temp_c": t.ravel().astype(np.float32),
        "dwpt_c": td.ravel(),
        "spfh_gkg": (q * 1000).ravel().astype(np.float32),
        "u_ms": u.ravel().astype(np.float32),
        "v_ms": v.ravel().astype(np.float32),
        "below_ground": (pres > psfc[None]).ravel(),
    })
    df["point"] = df["point"].astype("category")
    df["icao"] = df["icao"].astype("category")
    df["source"] = df["source"].astype("category")
    return df.sort_values(["icao", "point", "pres_hpa"], ascending=[True, True, False]).reset_index(drop=True)


def build_surface(C: Ctx, init, valid, lead, sc, sh) -> pd.DataFrame:
    S = C.S
    pts = POINTS + ["interp"]
    out = {}
    for name, a in sc.items():
        out[name] = np.concatenate([a, _interp(C.w, a)[:, None]], axis=1)  # (S,5)
    rows = {
        "wmo": np.repeat(C.st.wmo.values, 5).astype(np.int32),
        "icao": np.repeat(C.st.icao.values, 5),
        "point": np.tile(pts, S),
        "is_nearest": np.concatenate([C.c_near, np.zeros((S, 1), bool)], axis=1).ravel(),
        "grid_i": np.concatenate([C.ci, C.st.frac_i.values[:, None]], axis=1).ravel().astype(np.float32),
        "grid_j": np.concatenate([C.cj, C.st.frac_j.values[:, None]], axis=1).ravel().astype(np.float32),
        "model_lat": np.concatenate([C.c_lat, C.st.stn_lat.values[:, None]], axis=1).ravel().astype(np.float32),
        "model_lon": np.concatenate([C.c_lon, C.st.stn_lon.values[:, None]], axis=1).ravel().astype(np.float32),
        "model_elev_m": out["zsfc"].ravel(),
        "sfc_pres_hpa": out["psfc"].ravel() / 100.0,
        "t2m_c": out["t2m"].ravel() - 273.15,
        "td2m_c": out["td2m"].ravel() - 273.15,
        "q2m_gkg": out["q2m"].ravel() * 1000,
        "u10_ms": out["u10"].ravel(), "v10_ms": out["v10"].ravel(),
        "refc_dbz": out["refc"].ravel(), "maxref1km_1h_dbz": out["maxref1km"].ravel(),
        "prate_mmhr": out["prate"].ravel() * 3600.0, "apcp1h_mm": out["apcp1h"].ravel(),
        "sbcape": out["sbcape"].ravel(), "sbcin": out["sbcin"].ravel(),
        "mlcape": out["mlcape"].ravel(), "mlcin": out["mlcin"].ravel(),
        "mucape": out["mucape"].ravel(), "mucin": out["mucin"].ravel(),
        "pwat_mm": out["pwat"].ravel(), "hpbl_m": out["hpbl"].ravel(),
    }
    df = pd.DataFrame(rows)
    # halo statistics around the station location (same value on all 5 rows of a station)
    d = C.h_dist
    for name in HALO_STAT_FIELDS:
        a = sh[name].astype(np.float64)
        if name == "prate":
            a = a * 3600.0
        for r in C.radii:
            m = np.where(d <= r, a, np.nan)
            with np.errstate(all="ignore"):
                mx = np.nanmax(m.reshape(S, -1), axis=1)
            df[f"{name}_max_{r}km"] = np.repeat(mx, 5).astype(np.float32)
    rr = sh["refc"].astype(np.float64)
    for r in C.radii:
        inr = d <= r
        with np.errstate(all="ignore"):
            frac = (np.where(inr, rr >= 35.0, False).sum(axis=(1, 2)) / inr.sum(axis=(1, 2)))
        df[f"refc_frac_ge35_{r}km"] = np.repeat(frac, 5).astype(np.float32)
    df.insert(2, "init_time", pd.Timestamp(init))
    df.insert(3, "valid_time", pd.Timestamp(valid))
    df.insert(4, "lead_h", np.int16(lead))
    df.insert(5, "source", SOURCE)
    for c in df.columns:
        if df[c].dtype == np.float64:
            df[c] = df[c].astype(np.float32)
    return df


def write_halo_nc(C: Ctx, path: Path, init, valid, lead, ph, sh):
    import xarray as xr
    H = C.H
    dims3 = ("station", "pres", "y", "x")
    dims2 = ("station", "y", "x")
    lsd = {"HGT": 1, "TMP": 2, "SPFH": 6, "UGRD": 2, "VGRD": 2}
    names3 = {"HGT": "hght_msl_m", "TMP": "temp_k", "SPFH": "spfh_kgkg", "UGRD": "u_ms", "VGRD": "v_ms"}
    ds = xr.Dataset(coords=dict(
        station=C.st.icao.values.astype(str), pres=np.array(C.levels, np.float32),
        y=np.arange(-H, H + 1), x=np.arange(-H, H + 1)))
    ds["wmo"] = ("station", C.st.wmo.values.astype(np.int32))
    ds["center_i"] = ("station", C.st.halo_ci.values.astype(np.int32))
    ds["center_j"] = ("station", C.st.halo_cj.values.astype(np.int32))
    enc = {}
    for v, nm in names3.items():
        ds[nm] = (dims3, np.ascontiguousarray(ph[v].transpose(1, 0, 2, 3)))
        enc[nm] = dict(zlib=True, complevel=3, least_significant_digit=lsd[v], shuffle=True)
    for nm, a in sh.items():
        ds[f"sfc_{nm}"] = (dims2, a.astype(np.float32))
        enc[f"sfc_{nm}"] = dict(zlib=True, complevel=3, least_significant_digit=None if nm in ("q2m",) else 2,
                                shuffle=True)
    ds.attrs.update(init_time=str(init), valid_time=str(valid), lead_h=lead, source=SOURCE,
                    note=("Halo patches centred on the grid point nearest each station; x=+i (east, grid), "
                          "y=+j (north, grid). Winds earth-relative. Units as in GRIB (sfc_*: K, Pa, kg/kg, "
                          "kg m-2 s-1 for prate, kg m-2 for apcp1h/pwat). Halo lat/lon in grid/halo_latlon.nc."),
                    pressure_levels_note="below-ground values are UPP extrapolations; mask with sfc_psfc")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".nc.tmp")
    ds.to_netcdf(tmp, encoding=enc, engine="netcdf4")
    os.replace(tmp, path)


def write_halo_latlon(C: Ctx):
    import xarray as xr
    H = C.H
    ds = xr.Dataset(coords=dict(station=C.st.icao.values.astype(str), y=np.arange(-H, H + 1), x=np.arange(-H, H + 1)))
    ds["lat"] = (("station", "y", "x"), C.h_lat.astype(np.float32))
    ds["lon"] = (("station", "y", "x"), C.h_lon.astype(np.float32))
    ds["dist_km"] = (("station", "y", "x"), C.h_dist.astype(np.float32))
    ds["terrain_m"] = (("station", "y", "x"),
                       C.halo(np.load(C.out / "grid" / "terrain.npy")).astype(np.float32))
    ds.to_netcdf(C.out / "grid" / "halo_latlon.nc")


# ----------------------------------------------------------------------------- driver
def _worker(cfg, init_s, lead):
    init = datetime.strptime(init_s, "%Y%m%d%H").replace(tzinfo=timezone.utc)
    try:
        return process_pair(cfg, init, lead)
    except Exception as e:  # keep going; record error
        valid = init + timedelta(hours=lead)
        return dict(init_time=init.strftime("%Y-%m-%dT%H:%MZ"), lead_h=lead,
                    valid_time=valid.strftime("%Y-%m-%dT%H:%MZ"), status="error",
                    message=(repr(e) + " | " + traceback.format_exc().splitlines()[-2])[:400])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--one", nargs=2, metavar=("INIT_YYYYMMDDHH", "LEAD"))
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--retry-missing", action="store_true")
    ap.add_argument("--force", action="store_true", help="redo pairs already done")
    ap.add_argument("--workers", type=int, default=None)
    args = ap.parse_args()
    cfg = load_config()
    out = project_path(cfg["grib"]["out_dir"])
    man_path = out / "manifest.csv"
    C = _ctx(cfg)
    if not (out / "grid" / "halo_latlon.nc").exists() or \
            os.path.getmtime(out / "grid" / "halo_latlon.nc") < os.path.getmtime(out / "station_gridpoints.csv"):
        write_halo_latlon(C)

    if args.one:
        init = datetime.strptime(args.one[0], "%Y%m%d%H").replace(tzinfo=timezone.utc)
        r = process_pair(cfg, init, int(args.one[1]))
        r["finished_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        append_manifest(man_path, r)
        print(r)
        return

    plan = plan_pairs(cfg)
    man = read_manifest(man_path)
    key = lambda it, L: (it.strftime("%Y-%m-%dT%H:%MZ"), str(L))
    mstat = {(r.init_time, str(r.lead_h)): (r.status, r.station_set_hash) for r in man.itertuples()}
    import json
    reg_p = out / "grid" / "station_sets.json"
    reg = json.loads(reg_p.read_text()) if reg_p.exists() else {}
    cur = set(C.st.icao)
    covered = {h for h, ics in reg.items() if cur <= set(ics)}  # sets that include all current stations
    todo = []
    counts = {}
    for r in plan.itertuples():
        st, h = mstat.get(key(r.init_time, r.lead_h), ("todo", ""))
        if st == "done" and h not in covered:
            st = "stale"
        counts[st] = counts.get(st, 0) + 1
        if args.force or st in ("todo", "error", "stale") or (st == "missing" and args.retry_missing):
            todo.append(r)
    print(f"plan: {len(plan)} pairs ({plan.attrs.get('n_extra', 0)} extra valid times); status {counts}; "
          f"to do now: {len(todo)}; stations {C.S} (hash {C.station_hash})")
    if args.plan or not args.run:
        return
    if args.limit:
        todo = todo[:args.limit]
    nw = args.workers or int(cfg["grib"]["workers_pairs"])
    t0 = time.time()
    done = 0
    nbytes = 0
    log = out / "logs"
    log.mkdir(exist_ok=True)
    logf = open(log / "backfill.log", "a")
    with ProcessPoolExecutor(max_workers=nw) as ex:
        futs = {ex.submit(_worker, cfg, r.init_time.strftime("%Y%m%d%H"), int(r.lead_h)): r for r in todo}
        for fu in as_completed(futs):
            r = fu.result()
            r["finished_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            append_manifest(man_path, r)
            done += 1
            nbytes += int(r.get("bytes") or 0)
            el = time.time() - t0
            eta_h = (len(todo) - done) * el / done / 3600
            msg = (f"{r['finished_utc']} {done}/{len(todo)} {r['init_time']} f{int(r['lead_h']):03d} "
                   f"{r['status']} {r.get('seconds', '')}s {r.get('message', '')} | "
                   f"{nbytes/1e6/el:.1f} MB/s, {el/done:.1f} s/pair, ETA {eta_h:.2f} h")
            print(msg, flush=True)
            logf.write(msg + "\n")
            logf.flush()


if __name__ == "__main__":
    main()
