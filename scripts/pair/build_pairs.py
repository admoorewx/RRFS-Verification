#!/usr/bin/env python
"""Pair observed RAOBs with every forecast profile of the model under test valid at their nominal time; compute
errors and derived parameters. Phase 3 of the sounding verification (decisions D-400..D-4NN in logbook/DECISION_LOG.md).

Steps (all incremental, all idempotent):
  1. obs cache    : every RAOB (QC'd or not) -> common 100-m AGL grid + standard pressure levels + MetPy
                    derived parameters. One npz per obs (month, station) part, rebuilt only when that part changes;
                    derived parameters are reused per sounding (content hash).
  2. date units   : for every valid date with RAOBs, load every GRIB (5 points x leads) and BUFKIT (all leads)
                    profile valid at a RAOB's nominal time, put it on the same grids, compute model-minus-obs
                    errors (long format), the best-of-4-corner oracle and the 4-corner spread, the model
                    convective-contamination flags and model derived parameters (cached per profile hash).
                    A date is redone only when its fingerprint (obs content + QC flags + model input files +
                    config + code version) changes.
  3. consolidate  : derived.parquet (obs + model + model-minus-obs differences + regimes), regimes.parquet,
                    pairs_index.parquet, counts.

Run:  ~/miniconda3/envs/rrfs_verif/bin/python scripts/pair/build_pairs.py [--workers N] [--dates 2026-08-13,...]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common import model as M  # noqa: E402
from scripts.common.config import load_config, mpath, project_path  # noqa: E402
from scripts.common import thermo  # noqa: E402
from scripts.common.vertical import interp_nogap, monotonic_mask  # noqa: E402
from scripts.pair import derived as dmod  # noqa: E402

CODE_VERSION = "pair-1.0"   # bump to force every unit to be recomputed

# variable slots of the gridded arrays
# AGL arrays : 0 p_hpa, 1 temp_c, 2 dwpt_c, 3 mixr_gkg, 4 u_ms, 5 v_ms, 6 t_rel_s (obs only: time - nominal)
# PLEV arrays: 0 hght_msl_m, 1 temp_c, 2 dwpt_c, 3 mixr_gkg, 4 u_ms, 5 v_ms, 6 t_rel_s
NV = 7
I_P = I_Z = 0
I_T, I_TD, I_W, I_U, I_V, I_TS = 1, 2, 3, 4, 5, 6
CORNERS = ["c00", "c10", "c01", "c11"]

# Generic source IDs (D-016). Dates paired before D-016 hold the legacy IDs (bufkit_aws, bufkit_aws_tm, grib3km);
# readers map them with common.model.canon_source. CODE_VERSION was deliberately not bumped for the renaming, so
# those dates are not re-paired.
SOURCES = [M.BUFKIT, M.BUFKIT_TM, M.GRIB]
POINTS = ["nearest", "c00", "c10", "c01", "c11", "interp", "best4", "spread4"]
EST_TYPES = ["model", "oracle", "spread"]
VARS_AGL = ["temp_c", "dwpt_c", "mixr_gkg", "u_ms", "v_ms", "wspd_ms", "wdir_deg"]
VARS_PLEV = VARS_AGL + ["hght_m"]
def phase_names(cfg) -> list[str]:
    """Phase categories: the profile's model phases in order, plus 'unknown' (RRFS: parallel, prod, unknown)."""
    return [p["name"] for p in cfg.get("model_phases", [])] + ["unknown"]
MAPQ = ["good", "fair", "poor", "grid"]
HOUR_CLASSES = ["00", "12", "18", "other"]   # D-010 / D-413


def hour_class(nominal_ns) -> np.ndarray:
    h = pd.to_datetime(pd.Series(np.asarray(nominal_ns, dtype="int64")), utc=True).dt.hour.to_numpy()
    return np.where(h == 0, "00", np.where(h == 12, "12", np.where(h == 18, "18", "other"))).astype(object)
QC_KEYS = ["qc_pass", "qc_data_ok", "qc_env_ok", "qc_partial", "qc_deep_sat", "qc_ascent_anom",
           "qc_sfc_bad", "qc_duplicate", "qc_time_bad"]

ERR_SCHEMA = pa.schema([
    ("wmo", pa.int32()), ("icao", pa.dictionary(pa.int32(), pa.string())),
    ("nominal_time", pa.timestamp("us", tz="UTC")), ("init_time", pa.timestamp("us", tz="UTC")),
    ("lead_h", pa.int16()), ("source", pa.dictionary(pa.int32(), pa.string())),
    ("point", pa.dictionary(pa.int32(), pa.string())), ("is_nearest", pa.bool_()),
    ("estimate_type", pa.dictionary(pa.int32(), pa.string())), ("level", pa.int16()),
    ("variable", pa.dictionary(pa.int32(), pa.string())), ("model", pa.float32()), ("obs", pa.float32()),
    ("error", pa.float32()), ("qc_pass", pa.bool_()), ("qc_data_ok", pa.bool_()), ("qc_env_ok", pa.bool_()),
    ("model_conv", pa.bool_()), ("phase", pa.dictionary(pa.int32(), pa.string())),
    ("dz_elev_m", pa.float32()), ("map_quality", pa.dictionary(pa.int32(), pa.string())),
    ("hour_class", pa.dictionary(pa.int32(), pa.string())),
])


# ----------------------------------------------------------------------------------------------- helpers
def to_ns(s) -> np.ndarray:
    """Any datetime-like Series/array -> int64 ns since epoch (UTC)."""
    s = pd.to_datetime(pd.Series(s), utc=True)
    return s.dt.as_unit("ns").astype("int64").to_numpy()


def ns_to_ts(x) -> pd.Series:
    return pd.to_datetime(pd.Series(np.asarray(x, dtype="int64")), utc=True)


def h8(*parts) -> str:
    h = hashlib.blake2b(digest_size=8)
    for p in parts:
        h.update(p if isinstance(p, bytes) else str(p).encode())
    return h.hexdigest()


def file_sig(p: Path) -> str:
    st = p.stat()
    return f"{p.name}:{st.st_size}:{int(st.st_mtime)}"


def grids(cfg):
    a = cfg["vertical"]["agl_heights_m"]
    Z = np.arange(a["start"], a["stop"] + a["step"] / 2, a["step"], dtype="f8")
    P = np.asarray(cfg["vertical"]["pressure_levels_hpa"], dtype="f8")
    return Z, P


def cfg_hash(cfg):
    sub = {k: cfg.get(k) for k in ("vertical", "errors", "model_phases")}
    sub["pairs"] = {k: v for k, v in cfg["pairs"].items() if k not in ("workers",)}
    return h8(json.dumps(sub, sort_keys=True, default=str), CODE_VERSION, dmod.DERIVED_VERSION)


def phase_of(init_ns: np.ndarray, cfg) -> np.ndarray:
    out = np.full(len(init_ns), "unknown", dtype=object)
    d = pd.to_datetime(pd.Series(init_ns), utc=True).dt.tz_convert(None).dt.normalize()
    for ph in cfg.get("model_phases", []):
        m = d >= pd.Timestamp(ph["start"])
        if ph.get("end"):
            m &= d <= pd.Timestamp(ph["end"])
        out[m.to_numpy()] = ph["name"]
    return out


# ------------------------------------------------------------------------------------- vertical gridding
def grid_obs(df: pd.DataFrame, nominal_ns: int, Z, PLEV, gaps) -> tuple[np.ndarray, np.ndarray]:
    """One RAOB (native levels, ascent order) -> (AGL[7,nz], PLEV[7,np]). AGL is above the launch surface."""
    z = df["hght_agl_m"].to_numpy("f8")
    p = df["pres_hpa"].to_numpy("f8")
    keep = monotonic_mask(z) & np.isfinite(p) & (p > 0)
    df = df.loc[keep]
    z, p = z[keep], p[keep]
    zm = df["hght_msl_m"].to_numpy("f8")
    t = df["temp_c"].to_numpy("f8")
    td = df["dwpt_c"].to_numpy("f8")
    td = np.where(td > t + 0.5, np.nan, td)
    w = thermo.mixing_ratio_gkg_from_td(td, p)
    u, v = df["u_ms"].to_numpy("f8"), df["v_ms"].to_numpy("f8")
    ts = (to_ns(df["obs_time"]) - nominal_ns) / 1e9
    gt, gw = gaps["thermo"], gaps["wind"]
    A = np.full((NV, len(Z)), np.nan)
    A[I_P] = np.exp(interp_nogap(z, np.log(p), Z))
    A[I_T] = interp_nogap(z, t, Z, gt)
    A[I_TD] = interp_nogap(z, td, Z, gt)
    A[I_W] = interp_nogap(z, w, Z, gt)
    A[I_U] = interp_nogap(z, u, Z, gw)
    A[I_V] = interp_nogap(z, v, Z, gw)
    A[I_TS] = interp_nogap(z, ts, Z)
    x, xt = -np.log(p), -np.log(PLEV)
    B = np.full((NV, len(PLEV)), np.nan)
    B[I_Z] = interp_nogap(x, zm, xt)
    B[I_T] = interp_nogap(x, t, xt, gt, z)
    B[I_TD] = interp_nogap(x, td, xt, gt, z)
    B[I_W] = interp_nogap(x, w, xt, gt, z)
    B[I_U] = interp_nogap(x, u, xt, gw, z)
    B[I_V] = interp_nogap(x, v, xt, gw, z)
    B[I_TS] = interp_nogap(x, ts, xt)
    return A.astype("f4"), B.astype("f4")


def grid_model(z_agl, p, t, td, q, u, v, sfc: dict, Z, PLEV) -> tuple[np.ndarray, np.ndarray]:
    """One model column (above-ground levels only) -> (AGL[7,nz], PLEV[7,np]).

    The surface (2 m T/Td/q at z=2 m, 10 m wind at z=10 m, psfc) is prepended (D-402). AGL level 0 is the
    screen level: it takes the 2 m / 10 m values directly. No extrapolation below the surface or above the top.
    """
    o = np.argsort(z_agl)
    z_agl, p, t, td, q, u, v = (np.asarray(a, "f8")[o] for a in (z_agl, p, t, td, q, u, v))
    w = thermo.mixing_ratio_gkg_from_q(q)
    elev, ps = sfc.get("elev", np.nan), sfc.get("psfc", np.nan)
    t2, q2, u10, v10 = (sfc.get(k, np.nan) for k in ("t2", "q2", "u10", "v10"))
    td2 = float(thermo.dewpoint_c_from_q(q2, ps)) if np.isfinite(q2) and np.isfinite(ps) else np.nan
    w2 = float(thermo.mixing_ratio_gkg_from_q(q2)) if np.isfinite(q2) else np.nan
    has_sfc = np.isfinite(ps)
    # thermo source (z>2 m) with the 2 m level; wind source (z>10 m) with the 10 m level
    kt, kw = z_agl > 2.0, z_agl > 10.0
    zt = np.concatenate([[2.0], z_agl[kt]]) if has_sfc else z_agl[kt]
    pre = (lambda a, s: np.concatenate([[s], a]) if has_sfc else a)
    pt = pre(p[kt], ps)
    tt, tdt, wt = pre(t[kt], t2), pre(td[kt], td2), pre(w[kt], w2)
    zw = np.concatenate([[10.0], z_agl[kw]]) if has_sfc else z_agl[kw]
    pw_ = pre(p[kw], ps)
    uw, vw = pre(u[kw], u10), pre(v[kw], v10)
    A = np.full((NV, len(Z)), np.nan)
    zp = np.concatenate([[0.0], zt]) if has_sfc else zt
    lp = np.concatenate([[np.log(ps)], np.log(pt)]) if has_sfc else np.log(pt)
    A[I_P] = np.exp(interp_nogap(zp, lp, Z))
    A[I_T] = interp_nogap(zt, tt, Z)
    A[I_TD] = interp_nogap(zt, tdt, Z)
    A[I_W] = interp_nogap(zt, wt, Z)
    A[I_U] = interp_nogap(zw, uw, Z)
    A[I_V] = interp_nogap(zw, vw, Z)
    if has_sfc and Z[0] == 0:
        A[I_P, 0], A[I_T, 0], A[I_TD, 0], A[I_W, 0], A[I_U, 0], A[I_V, 0] = ps, t2, td2, w2, u10, v10
    xt = -np.log(PLEV)
    B = np.full((NV, len(PLEV)), np.nan)
    B[I_Z] = interp_nogap(-np.log(pt), zt + elev, xt)
    B[I_T] = interp_nogap(-np.log(pt), tt, xt)
    B[I_TD] = interp_nogap(-np.log(pt), tdt, xt)
    B[I_W] = interp_nogap(-np.log(pt), wt, xt)
    B[I_U] = interp_nogap(-np.log(pw_), uw, xt)
    B[I_V] = interp_nogap(-np.log(pw_), vw, xt)
    return A.astype("f4"), B.astype("f4")


# ------------------------------------------------------------------------------------- variable matrices
def var_stack(G: np.ndarray, plev: bool) -> np.ndarray:
    """Gridded arrays [n,7,L] -> verification variables [n,nvar,L] in VARS_AGL / VARS_PLEV order."""
    u, v = G[:, I_U].astype("f8"), G[:, I_V].astype("f8")
    sp = np.hypot(u, v)
    with np.errstate(invalid="ignore"):
        dr = np.where(sp > 0, (270.0 - np.degrees(np.arctan2(v, u))) % 360.0, np.nan)
    out = [G[:, I_T], G[:, I_TD], G[:, I_W], u, v, sp, dr]
    if plev:
        out.append(G[:, I_Z])
    return np.stack([np.asarray(a, "f8") for a in out], axis=1)


def errors_of(M: np.ndarray, O: np.ndarray, plev: bool, min_spd_ms: float) -> np.ndarray:
    """Model-minus-obs for stacked variables. Wind direction: circular, only where obs speed >= threshold."""
    E = M - O
    idir, ispd = VARS_AGL.index("wdir_deg"), VARS_AGL.index("wspd_ms")
    E[:, idir] = thermo.circ_diff(M[:, idir], O[:, idir])
    E[:, idir] = np.where(O[:, ispd] >= min_spd_ms, E[:, idir], np.nan)
    return E


# ------------------------------------------------------------------------------------- step 1: obs cache
def obs_part_job(args):
    part, cache_path, meta_rows, Zl, Pl, gaps, dcfg, fp = args
    old = {}
    if cache_path.exists():
        try:
            o = np.load(cache_path, allow_pickle=False)
            for h, d in zip(o["hash"], o["derived"]):
                old[h] = d
        except Exception:
            old = {}
    lv = pd.read_parquet(part)
    wmo_l, nom_l, hs, As, Bs, Ds = [], [], [], [], [], []
    n_new = 0
    for nom, g in lv.groupby("nominal_time", sort=True):
        nom_ns = int(to_ns([nom])[0])
        A, B = grid_obs(g, nom_ns, Zl, Pl, gaps)
        h = h8(A.tobytes(), B.tobytes(), json.dumps(dcfg, sort_keys=True), dmod.DERIVED_VERSION)
        if h in old:
            d = old[h]
        else:
            r = dmod.compute(Zl, A[I_P], A[I_T], A[I_TD], A[I_U], A[I_V], dcfg)
            d = np.array([r[k] for k in dmod.PARAMS], "f8")
            n_new += 1
        wmo_l.append(int(g["wmo"].iloc[0])); nom_l.append(nom_ns); hs.append(h)
        As.append(A); Bs.append(B); Ds.append(d)
    tmp = cache_path.with_suffix(".tmp.npz")
    np.savez(tmp, wmo=np.array(wmo_l, "i4"), nominal_ns=np.array(nom_l, "i8"), hash=np.array(hs, "U16"),
             agl=np.array(As, "f4").reshape(-1, NV, len(Zl)), plev=np.array(Bs, "f4").reshape(-1, NV, len(Pl)),
             derived=np.array(Ds, "f8").reshape(-1, len(dmod.PARAMS)), fp=np.array(fp))
    os.replace(tmp, cache_path)
    return part.name, len(hs), n_new


def build_obs_cache(cfg, obs_dir: Path, out: Path, workers: int):
    Zl, Pl = grids(cfg)
    gaps = cfg["pairs"]["obs_max_interp_gap_m"]
    dcfg = cfg["pairs"]["derived"]
    cdir = out / "cache" / "obs"
    cdir.mkdir(parents=True, exist_ok=True)
    ch = cfg_hash(cfg)
    jobs = []
    for part in sorted((obs_dir / "soundings.parquet").glob("*.parquet")):
        cp = cdir / (part.stem + ".npz")
        fp = h8(file_sig(part), ch)
        if cp.exists():
            try:
                if str(np.load(cp)["fp"]) == fp:
                    continue
            except Exception:
                pass
        jobs.append((part, cp, None, Zl, Pl, gaps, dcfg, fp))
    print(f"[obs cache] {len(jobs)} obs parts to (re)grid", flush=True)
    if jobs:
        with ProcessPoolExecutor(max(1, workers)) as ex:
            for name, n, n_new in ex.map(obs_part_job, jobs):
                print(f"  {name}: {n} soundings ({n_new} derived computed)", flush=True)


def load_obs_cache(out: Path):
    W, N, H, A, B, D = [], [], [], [], [], []
    for f in sorted((out / "cache" / "obs").glob("*.npz")):
        if f.name.endswith(".tmp.npz"):
            continue
        o = np.load(f)
        if len(o["wmo"]) == 0:
            continue
        W.append(o["wmo"]); N.append(o["nominal_ns"]); H.append(o["hash"])
        A.append(o["agl"]); B.append(o["plev"]); D.append(o["derived"])
    if not W:
        return None
    return dict(wmo=np.concatenate(W), nominal_ns=np.concatenate(N), hash=np.concatenate(H),
                agl=np.concatenate(A), plev=np.concatenate(B), derived=np.concatenate(D))


# ------------------------------------------------------------------------------------- model inputs
def list_grib(cfg):
    gdir = project_path(cfg["grib"]["out_dir"])
    leads = set(int(x) for x in cfg["model"]["grib"]["leads"])
    rows = []
    for f in gdir.glob("profiles/valid_month=*/prof_*_f*.parquet"):
        stem = f.stem  # prof_YYYYMMDDHH_fLLL
        try:
            init = pd.to_datetime(stem[5:15], format="%Y%m%d%H", utc=True)
            lead = int(stem.split("_f")[1])
        except Exception:
            continue
        if lead not in leads:
            continue
        sf = f.parent.parent.parent / "surface" / f.parent.name / f"sfc_{stem[5:]}.parquet"
        valid = init + pd.Timedelta(hours=lead)
        rows.append((f, sf if sf.exists() else None, int(to_ns([init])[0]), lead, int(to_ns([valid])[0])))
    return pd.DataFrame(rows, columns=["path", "sfc", "init_ns", "lead", "valid_ns"])


def list_bufkit(cfg):
    bdir = mpath("bufkit_cycles_dir")
    rows = []
    for f in bdir.glob("*.profiles.parquet"):
        cyc = f.name.split(".")[0]
        try:
            init = pd.to_datetime(cyc, format="%Y%m%d%H", utc=True)
        except Exception:
            continue
        sf = bdir / f"{cyc}.surface.parquet"
        rows.append((f, sf if sf.exists() else None, int(to_ns([init])[0])))
    return pd.DataFrame(rows, columns=["path", "sfc", "init_ns"])


def station_tables(cfg, out: Path):
    smap = mpath("station_map")
    if not smap.exists():                     # model without BUFKIT (profile bufkit.enabled: false)
        bm = pd.DataFrame(columns=["role", "wmo", "map_quality", "dist_km"])
    else:
        bm = pd.read_csv(smap)
    bm = bm[bm.role == "primary"]
    bk = {int(r.wmo): (str(r.map_quality), float(r.dist_km)) for r in bm.itertuples()}
    gp = pd.read_csv(project_path(cfg["grib"]["out_dir"]) / "station_gridpoints.csv")
    gd = {(int(r.wmo), str(r.point)): float(r.dist_km) if r.point != "interp" else 0.0 for r in gp.itertuples()}
    return bk, gd


# ------------------------------------------------------------------------------------- step 2: date unit
def load_grib_for(files: pd.DataFrame, need: dict):
    """need: valid_ns -> set(wmo). Returns list of profile dicts."""
    cols = ["wmo", "icao", "init_time", "lead_h", "point", "is_nearest", "model_lat", "model_lon", "model_elev_m",
            "sfc_pres_hpa", "pres_hpa", "hght_msl_m", "hght_agl_m", "temp_c", "dwpt_c", "spfh_gkg", "u_ms", "v_ms",
            "below_ground"]
    profs = []
    for r in files.itertuples():
        wm = need.get(r.valid_ns)
        if not wm:
            continue
        df = pd.read_parquet(r.path, columns=cols)
        df = df[df.wmo.isin(wm)]
        if df.empty:
            continue
        sf = pd.read_parquet(r.sfc) if r.sfc is not None else pd.DataFrame()
        if not sf.empty:
            sf = sf[sf.wmo.isin(wm)].set_index(["wmo", "point"])
        df["point"] = df["point"].astype(str)
        for (wmo, point), g in df.groupby(["wmo", "point"], sort=False, observed=True):
            g = g[~g.below_ground]
            s = sf.loc[(wmo, point)] if (not sf.empty and (wmo, point) in sf.index) else None
            sfc = {}
            meta = dict(wmo=int(wmo), source=M.GRIB, point=point, init_ns=r.init_ns, lead=int(r.lead),
                        valid_ns=r.valid_ns, is_nearest=bool(g.is_nearest.iloc[0]) if len(g) else False,
                        model_elev_m=float(df.loc[g.index, "model_elev_m"].iloc[0]) if len(g) else np.nan)
            if s is not None:
                sfc = dict(elev=float(s.model_elev_m), psfc=float(s.sfc_pres_hpa), t2=float(s.t2m_c),
                           q2=float(s.q2m_gkg), u10=float(s.u10_ms), v10=float(s.v10_ms))
                meta.update(model_elev_m=float(s.model_elev_m), model_lat=float(s.model_lat),
                            model_lon=float(s.model_lon), is_nearest=bool(s.is_nearest),
                            point_refc_dbz=float(s.refc_dbz), point_prate_mmhr=float(s.prate_mmhr))
                for c in s.index:
                    if c.startswith(("refc_max_", "prate_max_", "refc_frac_ge35_")):
                        meta[c] = float(s[c])
            if len(g) == 0:
                continue
            if "elev" not in sfc:
                sfc["elev"] = meta["model_elev_m"]
            profs.append(dict(meta=meta, z=g.hght_agl_m.to_numpy(), p=g.pres_hpa.to_numpy(),
                              t=g.temp_c.to_numpy(), td=g.dwpt_c.to_numpy(), q=g.spfh_gkg.to_numpy(),
                              u=g.u_ms.to_numpy(), v=g.v_ms.to_numpy(), sfc=sfc))
    return profs


def load_bufkit_for(files: pd.DataFrame, need: dict, with_prev: bool):
    """BUFKIT profiles for (wmo, valid) in need, plus (if with_prev) the same cycle's profile 1 h earlier."""
    want = []
    for vns, wm in need.items():
        for w in wm:
            want.append((w, vns, 0))
            if with_prev:
                want.append((w, vns - 3600 * 10**9, 1))
    if not want:
        return []
    want = (pd.DataFrame(want, columns=["wmo", "valid_ns", "is_prev"]).sort_values("is_prev")
            .drop_duplicates(["wmo", "valid_ns"]))
    vmin, vmax = want.valid_ns.min(), want.valid_ns.max()
    sel = files[(files.init_ns <= vmax) & (files.init_ns >= vmin - 85 * 3600 * 10**9)]
    cols = ["wmo", "init_time", "valid_time", "lead_h", "model_lat", "model_lon", "model_elev_m", "level",
            "pres_hpa", "hght_agl_m", "temp_c", "dwpt_c", "u_ms", "v_ms", "spfh_gkg"]
    scols = ["wmo", "valid_time", "lead_h", "psfc_hpa", "t2m_c", "q2m_gkg", "u10_ms", "v10_ms", "tp01_mm",
             "c01m_mm", "min_omega_pas", "model_elev_m"]
    profs = []
    for r in sel.itertuples():
        df = pd.read_parquet(r.path, columns=cols)
        df["valid_ns"] = to_ns(df.valid_time)
        df = df.merge(want, on=["wmo", "valid_ns"])
        if df.empty:
            continue
        sf = pd.read_parquet(r.sfc, columns=scols) if r.sfc is not None else pd.DataFrame(columns=scols)
        sf["valid_ns"] = to_ns(sf.valid_time) if len(sf) else []
        sf = sf.set_index(["wmo", "valid_ns"])
        for (wmo, vns), g in df.groupby(["wmo", "valid_ns"], sort=False):
            g = g.sort_values("level")
            s = sf.loc[(wmo, vns)] if (wmo, vns) in sf.index else None
            if isinstance(s, pd.DataFrame):
                s = s.iloc[0]
            meta = dict(wmo=int(wmo), source=M.BUFKIT, point="nearest", init_ns=r.init_ns,
                        lead=int(g.lead_h.iloc[0]), valid_ns=int(vns), is_nearest=True,
                        model_elev_m=float(g.model_elev_m.iloc[0]), model_lat=float(g.model_lat.iloc[0]),
                        model_lon=float(g.model_lon.iloc[0]), is_prev=bool(g.is_prev.iloc[0]))
            sfc = dict(elev=float(g.model_elev_m.iloc[0]))
            if s is not None:
                sfc.update(psfc=float(s.psfc_hpa), t2=float(s.t2m_c), q2=float(s.q2m_gkg), u10=float(s.u10_ms),
                           v10=float(s.v10_ms))
                meta.update(bk_tp01_mm=float(s.tp01_mm), bk_c01m_mm=float(s.c01m_mm),
                            bk_min_omega_pas=float(s.min_omega_pas))
            profs.append(dict(meta=meta, z=g.hght_agl_m.to_numpy(), p=g.pres_hpa.to_numpy(),
                              t=g.temp_c.to_numpy(), td=g.dwpt_c.to_numpy(), q=g.spfh_gkg.to_numpy(),
                              u=g.u_ms.to_numpy(), v=g.v_ms.to_numpy(), sfc=sfc))
    return profs


def conv_flags(meta: dict, cc: dict) -> dict:
    f = {}
    if meta["source"] == M.GRIB:
        for r in cc["refc_radii_km"]:
            x = meta.get(f"refc_max_{r}km", np.nan)
            f[f"conv_refc{int(cc['refc_dbz'])}_{r}km"] = bool(x >= cc["refc_dbz"]) if np.isfinite(x) else None
        for r in cc["prate_radii_km"]:
            x = meta.get(f"prate_max_{r}km", np.nan)
            f[f"conv_prate{cc['prate_mmhr']:g}_{r}km"] = bool(x >= cc["prate_mmhr"]) if np.isfinite(x) else None
        pr = cc["primary"]
        a = meta.get(f"refc_max_{pr['refc_radius_km']}km", np.nan)
        b = meta.get(f"prate_max_{pr['prate_radius_km']}km", np.nan)
        known = np.isfinite(a) or np.isfinite(b)
        f["model_conv"] = bool((np.isfinite(a) and a >= cc["refc_dbz"]) or (np.isfinite(b) and b >= cc["prate_mmhr"])) \
            if known else False
        f["model_conv_known"] = bool(known)
        x = meta.get("point_refc_dbz", np.nan)
        f["point_refc_ge"] = bool(x >= cc["refc_dbz"]) if np.isfinite(x) else None
    else:
        a, b = meta.get("bk_tp01_mm", np.nan), meta.get("bk_min_omega_pas", np.nan)
        known = np.isfinite(a) or np.isfinite(b)
        f["conv_bk_tp01"] = bool(a >= cc["bufkit_tp01_mm"]) if np.isfinite(a) else None
        f["conv_bk_omega"] = bool(b <= cc["bufkit_min_omega_pas"]) if np.isfinite(b) else None
        f["model_conv"] = bool(bool(f["conv_bk_tp01"]) or bool(f["conv_bk_omega"])) if known else False
        f["model_conv_known"] = bool(known)
    return f


def long_rows(Mv, Ov, E, levels, var_names, meta_df: pd.DataFrame, drop_nan: bool) -> pd.DataFrame:
    """[n,nvar,L] arrays + per-profile meta -> long DataFrame."""
    n, nv, L = E.shape
    pi = np.repeat(np.arange(n), nv * L)
    vi = np.tile(np.repeat(np.arange(nv), L), n)
    li = np.tile(np.arange(L), n * nv)
    e = E.reshape(-1)
    keep = np.isfinite(e) if drop_nan else np.ones(len(e), bool)
    pi, vi, li = pi[keep], vi[keep], li[keep]
    df = meta_df.iloc[pi].reset_index(drop=True)
    df["level"] = levels[li].astype("i2")
    df["variable"] = pd.Categorical.from_codes(vi, categories=var_names)
    df["model"] = Mv.reshape(-1)[keep].astype("f4")
    df["obs"] = Ov.reshape(-1)[keep].astype("f4")
    df["error"] = e[keep].astype("f4")
    return df


def to_table(df: pd.DataFrame, var_names, phases) -> pa.Table:
    cats = dict(source=SOURCES, point=POINTS, estimate_type=EST_TYPES, phase=phases, map_quality=MAPQ,
                hour_class=HOUR_CLASSES)
    for c, cl in cats.items():
        df[c] = pd.Categorical(df[c], categories=cl)
    df["icao"] = df["icao"].astype(str).astype("category")
    df["variable"] = pd.Categorical(df["variable"].astype(str), categories=var_names)
    for c in ("nominal_time", "init_time"):
        df[c] = pd.to_datetime(df[c], utc=True).dt.as_unit("us")
    return pa.Table.from_pandas(df[[f.name for f in ERR_SCHEMA]], schema=ERR_SCHEMA, preserve_index=False)


def oracle_spread(Mv, Ov, E, groups, plev):
    """Best-of-4-corner oracle (min |error| per level) and 4-corner spread (max-min; circular for direction).
    groups: list of 4-index arrays (corner order c00,c10,c01,c11). All 4 corners must be finite."""
    if not groups:
        return None
    G = np.array(groups)
    Mg, Eg = Mv[G], E[G]   # [g,4,nv,L]
    O0 = Ov[G[:, 0]]
    allok = np.all(np.isfinite(Eg), axis=1)
    k = np.nanargmin(np.where(np.isfinite(Eg), np.abs(Eg), np.inf), axis=1)
    bestE = np.take_along_axis(Eg, k[:, None], axis=1)[:, 0]
    bestM = np.take_along_axis(Mg, k[:, None], axis=1)[:, 0]
    bestE[~allok] = np.nan
    bestM[~allok] = np.nan
    mok = np.all(np.isfinite(Mg), axis=1)
    spread = np.nanmax(Mg, axis=1) - np.nanmin(Mg, axis=1)
    idir, ispd = VARS_AGL.index("wdir_deg"), VARS_AGL.index("wspd_ms")
    dmax = np.zeros(Mg.shape[0:1] + Mg.shape[3:])
    for a in range(4):
        for b in range(a + 1, 4):
            dmax = np.fmax(dmax, np.abs(thermo.circ_diff(Mg[:, a, idir], Mg[:, b, idir])))
    spread[:, idir] = np.where(O0[:, ispd] >= 0, dmax, np.nan)
    spread[:, idir] = np.where(np.isfinite(E[G[:, 0], idir]), spread[:, idir], np.nan)  # obs speed rule
    spread[~mok] = np.nan
    spread = np.where(np.isfinite(O0), spread, np.nan)   # only where verifiable
    return bestM, bestE, spread, O0


def process_date(args):
    (date, obs_bundle, grib_files, bk_files, cfg, out, fp, bkmap, gdist) = args
    t0 = time.time()
    Zl, Pl = grids(cfg)
    pc = cfg["pairs"]
    min_spd = cfg["errors"]["wind_dir_min_speed_kt"] * thermo.MS_PER_KT
    ob = obs_bundle
    nS = len(ob["wmo"])
    sidx = {(int(w), int(n)): i for i, (w, n) in enumerate(zip(ob["wmo"], ob["nominal_ns"]))}
    need = defaultdict(set)
    for w, n in zip(ob["wmo"], ob["nominal_ns"]):
        need[int(n)].add(int(w))
    profs = load_grib_for(grib_files, need) + load_bufkit_for(bk_files, need, pc.get("time_matched_bufkit", True))
    # grid every model profile
    P = []
    for pr in profs:
        A, B = grid_model(pr["z"], pr["p"], pr["t"], pr["td"], pr["q"], pr["u"], pr["v"], pr["sfc"], Zl, Pl)
        m = pr["meta"]
        m["si"] = sidx.get((m["wmo"], m["valid_ns"]))
        P.append((m, A, B))
    # time-matched BUFKIT: blend N-1h and N (same cycle) at the time the balloon passed each level
    cur = [x for x in P if x[0]["source"] == M.BUFKIT and not x[0].get("is_prev") and x[0]["si"] is not None]
    prev = {(x[0]["wmo"], x[0]["init_ns"], x[0]["valid_ns"]): x for x in P if x[0].get("is_prev")
            or (x[0]["source"] == M.BUFKIT)}
    TM = []
    if pc.get("time_matched_bufkit", True):
        for m, A, B in cur:
            q = prev.get((m["wmo"], m["init_ns"], m["valid_ns"] - 3600 * 10**9))
            if q is None or m["lead"] < 1:
                continue
            Ao, Bo = ob["agl"][m["si"]], ob["plev"][m["si"]]
            wa = np.clip((Ao[I_TS] + 3600.0) / 3600.0, 0, 1)
            wb = np.clip((Bo[I_TS] + 3600.0) / 3600.0, 0, 1)
            A2 = np.where(wa >= 1, A, np.where(wa <= 0, q[1], (1 - wa) * q[1] + wa * A))
            B2 = np.where(wb >= 1, B, np.where(wb <= 0, q[2], (1 - wb) * q[2] + wb * B))
            m2 = dict(m, source=M.BUFKIT_TM)
            TM.append((m2, A2.astype("f4"), B2.astype("f4")))
    P = [x for x in P if x[0]["si"] is not None and not x[0].get("is_prev")] + TM
    # per-profile meta table
    qc = ob["qc"]
    rows = []
    for m, A, B in P:
        si = m["si"]
        f = conv_flags(m, pc["conv_flags"])
        if m["source"].startswith("bufkit"):
            mq, dist = bkmap.get(m["wmo"], ("poor", np.nan))
        else:
            mq, dist = "grid", gdist.get((m["wmo"], m["point"]), np.nan)
        r = dict(wmo=m["wmo"], icao=ob["icao"][si], nominal_ns=int(ob["nominal_ns"][si]), init_ns=m["init_ns"],
                 lead_h=m["lead"], source=m["source"], point=m["point"], is_nearest=m["is_nearest"],
                 estimate_type="model", model_lat=m.get("model_lat", np.nan), model_lon=m.get("model_lon", np.nan),
                 model_elev_m=m.get("model_elev_m", np.nan), obs_elev_m=float(ob["sfc_elev_m"][si]),
                 point_dist_km=dist, map_quality=mq, si=si)
        r["dz_elev_m"] = r["model_elev_m"] - r["obs_elev_m"]
        # obs surface pressure minus model surface pressure reduced (hypsometric) to the obs launch elevation
        pm0, tm0, po0 = float(A[I_P, 0]), float(A[I_T, 0]), float(ob["agl"][si][I_P, 0])
        r["model_psfc_hpa"] = pm0
        r["dpsfc_obs_minus_model_hpa"] = po0 - pm0 * np.exp(-9.80665 * (r["obs_elev_m"] - r["model_elev_m"])
                                                            / (287.04 * (tm0 + 273.15)))
        for k in ("point_refc_dbz", "point_prate_mmhr", "refc_max_10km", "refc_max_20km", "prate_max_10km",
                  "prate_max_20km", "bk_tp01_mm", "bk_c01m_mm", "bk_min_omega_pas"):
            r[k] = m.get(k, np.nan)
        r.update(f)
        for k in QC_KEYS:
            r[k] = bool(qc[k][si])
        rows.append(r)
    pairs = pd.DataFrame(rows)
    res = dict(date=date, n_obs=nS, n_prof=len(P))
    if pairs.empty:
        _write_date(out, date, {}, {}, pd.DataFrame(), pd.DataFrame(), fp)
        res["sec"] = time.time() - t0
        return res
    pairs["phase"] = phase_of(pairs.init_ns.to_numpy(), cfg)
    pairs["nominal_time"] = ns_to_ts(pairs.nominal_ns)
    pairs["hour_class"] = hour_class(pairs.nominal_ns.to_numpy())
    pairs["init_time"] = ns_to_ts(pairs.init_ns)
    pairs["model_conv"] = pairs["model_conv"].fillna(False).astype(bool)

    MA = np.stack([x[1] for x in P])
    MB = np.stack([x[2] for x in P])
    si = pairs.si.to_numpy()
    nrows = {}
    tmp_paths = {}
    meta_cols = ["wmo", "icao", "nominal_time", "init_time", "lead_h", "source", "point", "is_nearest",
                 "estimate_type", "qc_pass", "qc_data_ok", "qc_env_ok", "model_conv", "phase", "dz_elev_m",
                 "map_quality", "hour_class"]
    # 4-corner groups (same sounding, init, lead) for the oracle and the spread
    g = pairs[(pairs.source == M.GRIB) & pairs.point.isin(CORNERS)]
    groups = []
    for key, gg in g.groupby(["si", "init_ns", "lead_h"], sort=False):
        if len(gg) == 4 and set(gg.point) == set(CORNERS):
            groups.append(gg.reset_index().set_index("point").loc[CORNERS, "index"].to_numpy())
    groups = np.array(groups, dtype=int).reshape(-1, 4)
    drop_nan = pc.get("drop_nan_error_rows", True)
    chunk = int(pc.get("write_chunk_soundings", 10))
    for kind, Marr, Oarr, levels, vnames, is_p in (
            ("agl", MA, ob["agl"], Zl, VARS_AGL, False), ("plev", MB, ob["plev"], Pl, VARS_PLEV, True)):
        Mv = var_stack(Marr, is_p)
        Ov = var_stack(Oarr, is_p)[si]
        E = errors_of(Mv, Ov, is_p, min_spd)
        key = "n_agl_T" if kind == "agl" else "n_plev_T"
        pairs[key] = np.isfinite(E[:, vnames.index("temp_c")]).sum(axis=1)
        if len(groups):
            bestM, bestE, spread, O0 = oracle_spread(Mv, Ov, E, list(groups), is_p)
            gsi = si[groups[:, 0]]
        tdir = out / f"errors_{kind}" / f"valid_date={date}"
        tdir.mkdir(parents=True, exist_ok=True)
        tmp = tdir / "part-0.parquet.part"
        writer = pq.ParquetWriter(tmp, ERR_SCHEMA, compression="zstd")
        n = 0
        try:
            for c0 in range(0, nS, chunk):
                sel = np.flatnonzero((si >= c0) & (si < c0 + chunk))
                parts = []
                if len(sel):
                    parts.append(long_rows(Mv[sel], Ov[sel], E[sel], levels, vnames, pairs.iloc[sel][meta_cols],
                                           drop_nan))
                if len(groups):
                    gs = np.flatnonzero((gsi >= c0) & (gsi < c0 + chunk))
                    if len(gs):
                        base = pairs.iloc[groups[gs, 0]][meta_cols].reset_index(drop=True)
                        b1 = base.assign(point="best4", estimate_type="oracle", is_nearest=False, dz_elev_m=np.nan)
                        b2 = base.assign(point="spread4", estimate_type="spread", is_nearest=False, dz_elev_m=np.nan)
                        parts.append(long_rows(bestM[gs], O0[gs], bestE[gs], levels, vnames, b1, True))
                        parts.append(long_rows(np.full_like(spread[gs], np.nan), O0[gs], spread[gs], levels, vnames,
                                               b2, True))
                if parts:
                    t = to_table(pd.concat(parts, ignore_index=True), vnames, phase_names(cfg))
                    writer.write_table(t, row_group_size=1_000_000)
                    n += t.num_rows
        finally:
            writer.close()
        nrows[kind] = n
        tmp_paths[kind] = tmp
        del Mv, Ov, E

    # derived parameters (model rows; time-matched profiles are skipped), cached per profile content hash
    dc_path = out / "cache" / "derived" / f"{date}.parquet"
    old = {}
    if dc_path.exists():
        try:
            od = pd.read_parquet(dc_path)
            old = {h: r for h, r in zip(od.phash, od[dmod.PARAMS].to_numpy())}
        except Exception:
            old = {}
    drows = []
    n_new = 0
    for i, (m, A, B) in enumerate(P):
        if m["source"] == M.BUFKIT_TM or not pc["derived"].get("enabled", True):
            continue
        h = h8(A.tobytes(), json.dumps(pc["derived"], sort_keys=True), dmod.DERIVED_VERSION)
        if h in old:
            vals = old[h]
        else:
            r = dmod.compute(Zl, A[I_P], A[I_T], A[I_TD], A[I_U], A[I_V], pc["derived"])
            vals = np.array([r[k] for k in dmod.PARAMS], "f8")
            n_new += 1
        drows.append([i, h] + list(vals))
    dd = pd.DataFrame(drows, columns=["row", "phash"] + dmod.PARAMS)
    if len(dd):
        keep = ["wmo", "icao", "nominal_time", "init_time", "lead_h", "source", "point", "is_nearest", "phase",
                "model_conv", "dz_elev_m", "map_quality", "hour_class"]
        dd = pd.concat([pairs.loc[dd.row, keep].reset_index(drop=True), dd.drop(columns="row")], axis=1)
    pairs_out = pairs.drop(columns=["si", "nominal_ns", "init_ns"])
    _write_date(out, date, tmp_paths, nrows, pairs_out, dd, fp)
    res.update(n_derived_new=n_new, rows_agl=nrows["agl"], rows_plev=nrows["plev"],
               sec=round(time.time() - t0, 1))
    return res


def _atomic_parquet(table_or_df, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    if isinstance(table_or_df, pa.Table):
        pq.write_table(table_or_df, tmp, compression="zstd", row_group_size=1_000_000)
    else:
        table_or_df.to_parquet(tmp, index=False, compression="zstd")
    os.replace(tmp, path)


def _write_date(out: Path, date: str, tmp_paths: dict, nrows: dict, pairs, dd, fp):
    for kind in ("agl", "plev"):
        p = out / f"errors_{kind}" / f"valid_date={date}" / "part-0.parquet"
        tmp = tmp_paths.get(kind)
        if tmp is None or nrows.get(kind, 0) == 0:
            p.unlink(missing_ok=True)
            if tmp is not None:
                tmp.unlink(missing_ok=True)
        else:
            os.replace(tmp, p)
    for sub, df in (("pairs", pairs), ("derived", dd)):
        p = out / "cache" / sub / f"{date}.parquet"
        if df is None or len(df) == 0:
            p.unlink(missing_ok=True)      # date with RAOBs but (so far) no model data
        else:
            _atomic_parquet(df, p)
    st = out / "_state" / f"{date}.json"
    st.parent.mkdir(parents=True, exist_ok=True)
    st.write_text(json.dumps({"fp": fp, "utc": pd.Timestamp.utcnow().isoformat(), "code": CODE_VERSION}))


# ------------------------------------------------------------------------------------- step 3: consolidate
def classify_regimes(obs: pd.DataFrame, rc: dict) -> pd.DataFrame:
    """Regime of each OBSERVED sounding (D-006, D-411). obs has wmo, nominal_time, mlcape, pw_mm, mean_v_0_1km_ms,
    sbi_strength_c."""
    o = obs.copy()
    doy = o.nominal_time.dt.dayofyear.to_numpy()
    pw_pct = np.full(len(o), np.nan)
    for wmo, idx in o.groupby("wmo").groups.items():
        idx = np.asarray(list(idx))
        pw = o.loc[idx, "pw_mm"].to_numpy()
        d = doy[o.index.get_indexer(idx)]
        okp = np.isfinite(pw)
        for j, (pj, dj) in enumerate(zip(pw, d)):
            if not np.isfinite(pj):
                continue
            dd = np.abs(d - dj)
            dd = np.minimum(dd, 365 - dd)
            win = okp & (dd <= rc["dry_pw_window_days"])
            ref = pw[win] if win.sum() >= rc["dry_pw_min_n"] else pw[okp]
            pw_pct[o.index.get_indexer([idx[j]])[0]] = 100.0 * (np.sum(ref < pj) + 0.5 * np.sum(ref == pj)) / len(ref)
    o["pw_station_pctile"] = pw_pct
    ml = o.mlcape.to_numpy()
    o["is_preconv"] = ml >= rc["preconv_mlcape"]
    o["is_weak_preconv"] = (ml >= rc["weak_preconv_mlcape"]) & (ml < rc["preconv_mlcape"])
    o["is_dry_northerly"] = (pw_pct <= rc["dry_pw_percentile"]) & (o.mean_v_0_1km_ms.to_numpy() < 0) & \
        ~(ml >= rc["dry_max_mlcape"])
    o["is_sbi"] = o.sbi_strength_c.to_numpy() >= rc["sbi_min_strength_c"]
    reg = np.full(len(o), "other", dtype=object)
    reg[o.is_sbi.to_numpy()] = "stable_sbi"
    reg[o.is_dry_northerly.to_numpy()] = "dry_postfrontal"
    reg[o.is_weak_preconv.to_numpy()] = "weak_preconv"
    reg[o.is_preconv.to_numpy()] = "preconv"
    reg[~np.isfinite(ml) & ~o.is_sbi.to_numpy() & ~o.is_dry_northerly.to_numpy()] = "unknown"
    o["regime"] = reg
    return o


def consolidate(cfg, out: Path, obs_dir: Path):
    ob = load_obs_cache(out)
    if ob is None:
        return
    meta = pd.read_parquet(obs_dir / "soundings_meta.parquet")
    meta["wmo"] = meta.wmo.astype(int)
    meta["nominal_ns"] = to_ns(meta.nominal_time)
    od = pd.DataFrame(ob["derived"], columns=dmod.PARAMS)
    od.insert(0, "wmo", ob["wmo"].astype(int))
    od.insert(1, "nominal_ns", ob["nominal_ns"])
    od = od.merge(meta[["wmo", "nominal_ns", "icao", "nominal_hour", "sfc_elev_m"] + QC_KEYS],
                  on=["wmo", "nominal_ns"], how="left")
    od["nominal_time"] = ns_to_ts(od.nominal_ns)
    od["hour_class"] = hour_class(od.nominal_ns.to_numpy())
    reg = classify_regimes(od, cfg["pairs"]["regimes"])
    # obs surface-pressure sanity vs the model (D-414): median over short-lead pairs (<= 12 h, incl. f000)
    pp0 = [pd.read_parquet(f, columns=["wmo", "nominal_time", "lead_h", "dpsfc_obs_minus_model_hpa"])
           for f in sorted((out / "cache" / "pairs").glob("*.parquet"))]
    pp0 = [x for x in pp0 if len(x)]
    thr = cfg["pairs"].get("obs_psfc_suspect_hpa", 5.0)
    if pp0:
        x = pd.concat(pp0, ignore_index=True)
        x = x[x.lead_h <= 12].groupby(["wmo", "nominal_time"]).dpsfc_obs_minus_model_hpa.median()
        x = x.rename("obs_dpsfc_med_hpa").reset_index()
        x["nominal_time"] = pd.to_datetime(x.nominal_time, utc=True)
        reg = reg.merge(x, on=["wmo", "nominal_time"], how="left")
    else:
        reg["obs_dpsfc_med_hpa"] = np.nan
    reg["obs_psfc_suspect"] = reg.obs_dpsfc_med_hpa.abs() > thr
    rcols = ["wmo", "icao", "nominal_time", "nominal_hour", "hour_class", "regime", "pw_station_pctile", "is_preconv",
             "is_weak_preconv", "is_dry_northerly", "is_sbi", "mlcape", "pw_mm", "mean_v_0_1km_ms",
             "sbi_strength_c", "obs_dpsfc_med_hpa", "obs_psfc_suspect"] + QC_KEYS
    _atomic_parquet(reg[rcols], out / "regimes.parquet")

    dparts = [pd.read_parquet(f) for f in sorted((out / "cache" / "derived").glob("*.parquet"))]
    dparts = [d for d in dparts if len(d)]
    obs_rows = reg[["wmo", "icao", "nominal_time", "hour_class"] + dmod.PARAMS + ["regime", "obs_psfc_suspect"]
                   + QC_KEYS].copy()
    obs_rows["source"] = "raob"
    obs_rows["point"] = "obs"
    if dparts:
        md = pd.concat(dparts, ignore_index=True).drop(columns=["phash"])
        for c in ("source", "point", "map_quality", "phase", "hour_class"):
            md[c] = md[c].astype(str)
        md["nominal_time"] = pd.to_datetime(md.nominal_time, utc=True)
        key = ["wmo", "nominal_time"]
        oo = obs_rows[key + dmod.PARAMS + ["regime", "obs_psfc_suspect"] + QC_KEYS].rename(columns={k: f"{k}_obs" for k in dmod.PARAMS})
        md = md.merge(oo, on=key, how="left")
        for k in dmod.PARAMS:
            md[f"d_{k}"] = md[k] - md[f"{k}_obs"]      # model minus obs (D-412)
        md = md.drop(columns=[f"{k}_obs" for k in dmod.PARAMS])
        derived = pd.concat([obs_rows, md], ignore_index=True)
    else:
        derived = obs_rows
    _atomic_parquet(derived, out / "derived.parquet")

    pp = [pd.read_parquet(f) for f in sorted((out / "cache" / "pairs").glob("*.parquet"))]
    pp = [p for p in pp if len(p)]
    if pp:
        pairs = pd.concat(pp, ignore_index=True)
        pairs = pairs.merge(reg[["wmo", "nominal_time", "regime", "obs_psfc_suspect"]], on=["wmo", "nominal_time"], how="left")
        _atomic_parquet(pairs, out / "pairs_index.parquet")
        pairs.groupby(["source", "hour_class", "lead_h"]).size().rename("n_pairs").reset_index().to_csv(
            out / "pair_counts_by_hour_class.csv", index=False)
        cnt = (pairs.groupby(["source", "point", "lead_h"]).size().rename("n_pairs").reset_index())
        cnt2 = (pairs[pairs.qc_pass].groupby(["source", "point", "lead_h"]).size().rename("n_pairs_qc_pass")
                .reset_index())
        cnt = cnt.merge(cnt2, how="left").fillna({"n_pairs_qc_pass": 0})
        cnt.to_csv(out / "pair_counts.csv", index=False)
        print(f"[consolidate] {len(pairs)} model profiles paired with {pairs.groupby(['wmo','nominal_time']).ngroups}"
              f" RAOBs; derived rows {len(derived)}; regimes {reg.regime.value_counts().to_dict()}", flush=True)


# ------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obs-dir", help="obs processed dir (default: config obs.processed_dir)")
    ap.add_argument("--out-dir", help="output dir (default: config pairs.out_dir)")
    ap.add_argument("--workers", type=int)
    ap.add_argument("--dates", help="comma list of YYYY-MM-DD valid dates to (re)process")
    ap.add_argument("--force", action="store_true", help="ignore fingerprints (derived caches are still reused)")
    ap.add_argument("--limit", type=int, help="process at most N pending dates")
    ap.add_argument("--no-consolidate", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cfg = load_config()
    pc = cfg["pairs"]
    obs_dir = project_path(a.obs_dir or cfg["obs"]["processed_dir"])
    out = project_path(a.out_dir or pc["out_dir"])
    out.mkdir(parents=True, exist_ok=True)
    workers = a.workers or pc.get("workers", 4)
    t0 = time.time()

    build_obs_cache(cfg, obs_dir, out, workers)
    ob = load_obs_cache(out)
    if ob is None:
        print("no obs soundings cached; nothing to pair")
        return
    meta = pd.read_parquet(obs_dir / "soundings_meta.parquet")
    meta["wmo"] = meta.wmo.astype(int)
    meta["nominal_ns"] = to_ns(meta.nominal_time)
    meta = meta.drop_duplicates(["wmo", "nominal_ns"]).set_index(["wmo", "nominal_ns"])
    keys = list(zip(ob["wmo"].astype(int), ob["nominal_ns"]))
    mm = meta.reindex(keys)
    for k in QC_KEYS:
        mm[k] = mm[k].fillna(False).astype(bool)   # no QC result = failed (D-110)
    dates = pd.to_datetime(pd.Series(ob["nominal_ns"]), utc=True).dt.strftime("%Y-%m-%d").to_numpy()

    grib = list_grib(cfg)
    bk = list_bufkit(cfg)
    grib["vdate"] = pd.to_datetime(grib.valid_ns, utc=True).dt.strftime("%Y-%m-%d") if len(grib) else []
    bkmap, gdist = station_tables(cfg, out)
    ch = cfg_hash(cfg)
    smap = mpath("station_map")
    smap_sig = h8(file_sig(smap) if smap.exists() else "no-station-map",
                  file_sig(project_path(cfg["grib"]["out_dir"]) / "station_gridpoints.csv"))
    want = set(a.dates.split(",")) if a.dates else None
    jobs = []
    for d in sorted(set(dates)):
        if want and d not in want:
            continue
        sel = np.flatnonzero(dates == d)
        g = grib[grib.vdate == d] if len(grib) else grib
        dmin = pd.Timestamp(d, tz="UTC")
        lo, hi = int(to_ns([dmin - pd.Timedelta(hours=86)])[0]), int(to_ns([dmin + pd.Timedelta(days=1)])[0])
        b = bk[(bk.init_ns >= lo) & (bk.init_ns < hi)] if len(bk) else bk
        sub = mm.iloc[sel]
        fp = h8(ch, smap_sig, *ob["hash"][sel], sub[QC_KEYS].to_numpy().tobytes(),
                *sorted(file_sig(p) for p in g.path), *sorted(file_sig(p) for p in g.sfc if p is not None),
                *sorted(file_sig(p) for p in b.path), *sorted(file_sig(p) for p in b.sfc if p is not None))
        st = out / "_state" / f"{d}.json"
        if not a.force and st.exists() and json.loads(st.read_text()).get("fp") == fp:
            continue
        bundle = dict(wmo=ob["wmo"][sel], nominal_ns=ob["nominal_ns"][sel], agl=ob["agl"][sel], plev=ob["plev"][sel],
                      icao=sub["icao"].fillna("").astype(str).to_numpy(),
                      sfc_elev_m=sub["sfc_elev_m"].astype(float).to_numpy(),
                      qc={k: sub[k].to_numpy() for k in QC_KEYS})
        jobs.append((d, bundle, g, b, cfg, out, fp, bkmap, gdist))
    if a.limit:
        jobs = jobs[: a.limit]
    print(f"[dates] {len(set(dates))} dates with RAOBs, {len(jobs)} to (re)process; GRIB files {len(grib)}, "
          f"BUFKIT cycles {len(bk)}", flush=True)
    if a.dry_run:
        for j in jobs:
            print("  ", j[0], len(j[1]["wmo"]), "raobs", len(j[2]), "grib files", len(j[3]), "bufkit cycles")
        return
    n_fail = 0
    if jobs:
        with ProcessPoolExecutor(max(1, workers)) as ex:
            futs = {ex.submit(process_date, j): j[0] for j in jobs}
            for f in as_completed(futs):
                try:
                    r = f.result()
                    print(f"  {r}", flush=True)
                except Exception:
                    n_fail += 1
                    print(f"  FAILED {futs[f]}:\n{traceback.format_exc()}", flush=True)
    if not a.no_consolidate:
        consolidate(cfg, out, obs_dir)
    print(f"done in {time.time() - t0:.0f} s; {n_fail} failed dates", flush=True)
    if n_fail:
        sys.exit(1)


if __name__ == "__main__":
    main()
