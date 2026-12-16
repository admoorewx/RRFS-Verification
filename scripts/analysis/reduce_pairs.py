"""Stage 4a: one streaming pass over <pairs_dir>/errors_{agl,plev} -> compact sufficient statistics.

The long error tables hold ~10^9 rows for the full period (D-407), far more than fits in memory (7 GB machine). This
script reads one valid-date partition at a time, one column at a time, and accumulates (D-500):

  dense "families" of cells (each cell = one stratum x source/point/lead x variable x level), each with
    * totals            n, sum e, sum e^2, sum |e|                     -> bias, MAE, RMSE, SD
    * per-day sums      n_d, sum_d e (written per date to work/daily/) -> day-block bootstrap CI (D-501)
    * signed |e| histograms (81 bins)                                  -> Wilcoxon signed-rank p (D-502)
  families:
    base      qc_pass; every GRIB point (corners ranked by distance: near1..near4, interp, best4 oracle,
              spread4) x 8 leads, BUFKIT and time-matched BUFKIT x leads 0-84
    strata    one-at-a-time stratifications (hour class, month, phase, breakpoint segment, regime, QC, model
              convective flag) for GRIB interp / GRIB nearest (8 leads) and BUFKIT (12/24/48/72 h)
    conv5     GRIB points x leads split by the model convective flag (five-estimates question)
    pairdiff  paired |e_nearest| - |e_X| for X = 2nd/3rd/farthest corner and interp, by conv flag (D-504)
    bkgrib    BUFKIT vs GRIB nearest vs GRIB interp on identical (sounding, lead, pressure level) samples
  small arrays
    spread    4-corner spread bins vs |error| of nearest / interp / best4 (AGL layers)
    bestrank  which distance-ranked corner had the smallest |error|
  layer table (work/layers/): one row per sounding x source/point/lead x variable x layer (layer-mean error),
    used for station maps, layer summary tables, breakpoint tests (exact per-sounding statistics).

Re-running always redoes the full pass (about 1 min per valid date); outputs are overwritten atomically.
"""
from __future__ import annotations

import argparse
import shutil
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from an_common import (PHASE_NAMES, AGL_LEVELS, ANALYSIS_VERSION, BUFKIT_LEADS_MAX, FEATURED_LEADS, GRIB_LEADS,
                       GRIB_POINTS, LAYER_MIN_FRAC, LAYERS, SOUNDING_MIN_AGL_M, NHIST, NVL, PLEV_LUT, VAR_RES, VARS_AGL,
                       VARS_PLEV, VL, VL_OFF_AGL, VL_OFF_PLEV, hist_bin, load_config, parse_args_common,
                       paths, project_path, save_json)
from scripts.common.model import canon_source  # noqa: E402  (an_common puts the project root on sys.path)

SRC = ["grib", "bufkit", "bufkit_tm"]
PT = ["near1", "near2", "near3", "near4", "interp", "best4", "spread4", "nearest"]
CORNERS = ["c00", "c10", "c01", "c11"]
HOURS = ["00", "12", "18", "other"]
MAPQ = ["good", "fair", "poor", "grid"]             # BUFKIT point-to-RAOB map quality (D-203); GRIB = grid
REGIMES = ["preconv", "weak_preconv", "dry_postfrontal", "stable_sbi", "other", "unknown"]
NL = BUFKIT_LEADS_MAX + 1
BKG_LEADS = [L for L in GRIB_LEADS if L % 6 == 0]          # leads where BUFKIT and GRIB both exist
LAYER_BK_LEADS = [L for L in (0, 6, 12, 18, 24, 36, 48, 60, 72, 84) if L <= BUFKIT_LEADS_MAX]
SPREAD_EDGES_UNITS = np.array([2, 5, 10, 20, 30, 50, 75, 100, 150, 250], float)   # x VAR_RES
NSPREAD = len(SPREAD_EDGES_UNITS) + 1
AGL_LAYERS = [x for x in LAYERS if x[1] == "agl"]

# --------------------------------------------------------------------------- vertical-variable lookups
VAR_ALL = VARS_PLEV                                      # variable code order used internally
RES_OF_VAR = np.array([VAR_RES[v] for v in VAR_ALL], np.float32)
VL_VAR = np.array([VAR_ALL.index(v) for _, v, _ in VL], np.int16)
VL_RES = RES_OF_VAR[VL_VAR]


def vl_index(vtype, var_code, level):
    """VL cell index of each row (-1 when off-grid)."""
    out = np.full(len(level), -1, np.int64)
    if vtype == "agl":
        ok = (level >= SOUNDING_MIN_AGL_M) & (level <= AGL_LEVELS[-1]) & (level % 100 == 0) & (var_code < len(VARS_AGL))
        off = np.array([VL_OFF_AGL[v] for v in VARS_AGL] + [-1], np.int64)
        vc = np.where(var_code < len(VARS_AGL), var_code, len(VARS_AGL))
        out[ok] = off[vc[ok]] + level[ok] // 100
    else:
        lv = np.clip(level, 0, 1100)
        li = PLEV_LUT[lv]
        ok = li >= 0
        off = np.array([VL_OFF_PLEV[v] for v in VARS_PLEV], np.int64)
        out[ok] = off[var_code[ok]] + li[ok]
    return out


# layer of each VL cell (for the layer table and spread stats)
VL_LAYER = np.full(NVL, -1, np.int16)
for i, (vt, v, z) in enumerate(VL):
    for k, (name, lt, lo, hi) in enumerate(LAYERS):
        if vt != lt:
            continue
        if lt == "plev" and z == lo:
            VL_LAYER[i] = k
        elif lt == "agl" and ((k == 0 and lo <= z <= hi) or (k > 0 and lo < z <= hi)):
            VL_LAYER[i] = k
LAYER_NLEV = np.array([len([z for z in AGL_LEVELS if (lo <= z <= hi if k == 0 else lo < z <= hi)])
                       if lt == "agl" else 1 for k, (_, lt, lo, hi) in enumerate(LAYERS)])


# --------------------------------------------------------------------------- families
def build_families(months, segments):
    pl_base = [("grib", p, L) for p in GRIB_POINTS for L in GRIB_LEADS] + \
              [("bufkit", "nearest", L) for L in range(NL)] + \
              [("bufkit_tm", "nearest", L) for L in range(1, NL)]
    pl_str = [("grib", p, L) for p in ("interp", "near1") for L in GRIB_LEADS] + \
             [("bufkit", "nearest", L) for L in FEATURED_LEADS]
    strata = [("all", "all")] + [("hour", h) for h in HOURS] + [("month", m) for m in months] + \
             [("phase", p) for p in PHASE_NAMES] + [("segment", s) for s in segments] + \
             [("regime", r) for r in REGIMES] + [("qc", "all"), ("qc", "fail")] + \
             [("conv", "off"), ("conv", "on")] + [("bkmap", "good_only")]
    pl_conv = [("grib", p, L) for p in GRIB_POINTS for L in GRIB_LEADS]
    fam = {
        "base": {"dims": [("pl", pl_base), ("vl", VL)]},
        "strata": {"dims": [("stratum", strata), ("pl", pl_str), ("vl", VL)]},
        "conv5": {"dims": [("conv", ["off", "on"]), ("pl", pl_conv), ("vl", VL)]},
        "pairdiff": {"dims": [("conv", ["off", "on"]), ("comp", ["near2", "near3", "near4", "interp"]),
                              ("lead", GRIB_LEADS), ("vl", VL)]},
        "bkgrib": {"dims": [("series", ["e_bufkit", "e_grib_near1", "e_grib_interp", "dabs_bufkit_minus_near1"]),
                            ("lead", BKG_LEADS), ("vl", VL)]},
    }
    for f in fam.values():
        f["shape"] = [len(d[1]) for d in f["dims"]]
        f["ncell"] = int(np.prod(f["shape"]))
    return fam


def pl_lut(pl_list):
    lut = np.full((len(SRC), len(PT), NL), -1, np.int64)
    for i, (s, p, L) in enumerate(pl_list):
        lut[SRC.index(s), PT.index(p), L] = i
    return lut


# --------------------------------------------------------------------------- per-day worker
class DayAcc:
    def __init__(self, fam):
        self.fam = fam
        self.tot = {k: np.zeros((4, f["ncell"])) for k, f in fam.items()}
        self.hkeys = {k: [] for k in fam}

    def add(self, name, cell, err):
        ok = (cell >= 0) & np.isfinite(err)
        if not ok.any():
            return
        c, e = cell[ok], err[ok].astype(np.float64)
        n = self.fam[name]["ncell"]
        t = self.tot[name]
        t[0] += np.bincount(c, minlength=n)
        t[1] += np.bincount(c, e, minlength=n)
        t[2] += np.bincount(c, e * e, minlength=n)
        t[3] += np.bincount(c, np.abs(e), minlength=n)
        res = VL_RES[c % NVL]
        k = c * NHIST + hist_bin(e, res)
        u, cnt = np.unique(k, return_counts=True)
        self.hkeys[name].append((u, cnt))
        if len(self.hkeys[name]) >= 16:                   # keep memory bounded: merge the key lists
            self.hkeys[name] = [self._merge(self.hkeys[name])]

    @staticmethod
    def _merge(lst):
        u = np.concatenate([a for a, _ in lst]); c = np.concatenate([b for _, b in lst])
        uu, inv = np.unique(u, return_inverse=True)
        return uu, np.bincount(inv, c).astype(np.int64)

    def result(self):
        out = {}
        for k in self.fam:
            t = self.tot[k]
            nz = np.flatnonzero(t[0])
            if self.hkeys[k]:
                uu, cc = self._merge(self.hkeys[k])
            else:
                uu, cc = np.zeros(0, np.int64), np.zeros(0)
            out[k] = {"idx": nz, "tot": t[:, nz], "hk": uu, "hc": cc.astype(np.int64)}
        return out


COLS = ["wmo", "nominal_time", "init_time", "lead_h", "source", "point", "level", "variable", "error", "qc_pass",
        "model_conv", "hour_class", "map_quality"]


def iter_lead_slices(path):
    """Yield one dict of numpy columns per lead time.

    Only the compact Arrow table of one partition is held in memory (~45 B/row); the int64 work arrays exist for
    one lead at a time. Every downstream product (pivots across points, BUFKIT-vs-GRIB, layer means) only combines
    rows of the same lead, so slicing by lead is exact (D-500)."""
    import pyarrow.compute as pc
    tab = pq.read_table(path, columns=COLS)
    for L in np.unique(tab.column("lead_h").to_numpy()):
        sub = tab.filter(pc.equal(tab.column("lead_h"), int(L)))
        out = {}
        for c in COLS:
            col = sub.column(c).combine_chunks()
            if hasattr(col, "dictionary"):
                out[c] = (np.asarray(col.indices.to_numpy(zero_copy_only=False)), col.dictionary.to_pylist())
            elif c in ("nominal_time", "init_time"):
                out[c] = col.to_numpy(zero_copy_only=False).astype("datetime64[ns]").astype(np.int64)
            else:
                out[c] = col.to_numpy(zero_copy_only=False)
        del sub
        yield out
    del tab


def recode(codes_dict, target):
    codes, labels = codes_dict
    lut = np.array([target.index(l) if l in target else -1 for l in labels] + [-1], np.int64)
    return lut[np.where(codes < 0, len(labels), codes)]


def process_day(job):
    (date, files, fam, ctx) = job
    t0 = time.time()
    acc = DayAcc(fam)
    spread = np.zeros((5, 2, len(GRIB_LEADS), len(VARS_AGL), len(AGL_LAYERS), NSPREAD))
    bestrank = np.zeros((2, len(GRIB_LEADS), len(VARS_AGL), len(AGL_LAYERS), 4))
    luts = ctx["luts"]
    reg = ctx["regimes"]
    layer_frames = []
    n_snd = set()
    for vtype in ("agl", "plev"):
        for d in (d for f in files.get(vtype, []) for d in iter_lead_slices(f)):
            wmo = d["wmo"].astype(np.int64); nt = d["nominal_time"]; it = d["init_time"]
            lead = d["lead_h"].astype(np.int64); level = d["level"].astype(np.int64)
            src = recode((d["source"][0], canon_source(d["source"][1])), SRC)   # legacy IDs (D-016)
            pt_raw = recode(d["point"], CORNERS + PT)       # 0..3 corners, then PT codes + 4
            var = recode(d["variable"], VAR_ALL)
            hour = recode(d["hour_class"], HOURS)
            mq = recode(d["map_quality"], MAPQ)
            err = d["error"].astype(np.float32); qc = d["qc_pass"].astype(bool); conv = d["model_conv"].astype(bool)
            del d
            # sounding id within the day + attributes
            skey = wmo * 10**11 + nt // 10**9 // 60          # station x nominal minute
            usk, snd = np.unique(skey, return_inverse=True)
            n_snd.update(usk.tolist())
            s_wmo = usk // 10**11; s_nt = (usk % 10**11) * 60 * 10**9
            rk = pd.DataFrame({"wmo": s_wmo, "nt": s_nt}).merge(reg, on=["wmo", "nt"], how="left")
            s_reg = rk["regime_code"].fillna(REGIMES.index("unknown")).to_numpy(np.int64)
            s_month = np.array([ctx["months"].index(m) if m in ctx["months"] else -1 for m in
                                pd.to_datetime(s_nt, utc=True).strftime("%Y-%m")], np.int64)
            # corners -> distance rank
            pt = np.where(pt_raw >= 4, pt_raw - 4, -1)
            isc = (pt_raw >= 0) & (pt_raw < 4)
            if isc.any():
                rmat = ctx["rank"]                          # dict wmo -> 4 ranks (0..3)
                uw, wi = np.unique(wmo[isc], return_inverse=True)
                rm = np.array([rmat.get(int(w), [0, 1, 2, 3]) for w in uw], np.int64)
                pt[isc] = rm[wi, pt_raw[isc]]
            lead_c = np.clip(lead, 0, NL - 1)
            okb = (src >= 0) & (pt >= 0) & (var >= 0) & (lead >= 0) & (lead < NL)
            vl = np.where(okb, vl_index(vtype, np.maximum(var, 0), level), -1)
            okb &= vl >= 0
            okb &= ~((src >= 1) & (mq == MAPQ.index("poor")))   # D-011: BUFKIT points > 30 km away are dropped
            srcc, ptc = np.maximum(src, 0), np.maximum(pt, 0)
            # phase / breakpoint segment from the INIT time (the model that made the forecast)
            seg = np.searchsorted(ctx["bp_ns"], it, side="right")
            phase = np.searchsorted(ctx["phase_ns"][1:], it, side="right").astype(np.int64)   # profile phases

            # ---- base (qc_pass)
            pli = luts["base"][srcc, ptc, lead_c]
            cell = np.where(okb & qc & (pli >= 0), pli * NVL + vl, -1)
            acc.add("base", cell, err)

            # ---- strata
            f = fam["strata"]; npl = f["shape"][1]
            pli = luts["strata"][srcc, ptc, lead_c]
            base_ok = okb & (pli >= 0)
            sidx = ctx["sidx"]
            def add_str(mask, sval):
                st = np.where(mask, sval, -1)
                c = np.where(base_ok & (st >= 0), (st * npl + pli) * NVL + vl, -1)
                acc.add("strata", c, err)
            add_str(qc, np.full(len(err), sidx[("all", "all")]))
            add_str(qc & (hour >= 0), np.array([sidx[("hour", h)] for h in HOURS] + [-1])[hour])
            mo = s_month[snd]
            add_str(qc & (mo >= 0), np.array([sidx[("month", m)] for m in ctx["months"]] + [-1])[mo])
            add_str(qc, np.array([sidx[("phase", p)] for p in PHASE_NAMES])[phase])
            add_str(qc, np.array([sidx[("segment", s)] for s in ctx["segments"]])[seg])
            add_str(qc, np.array([sidx[("regime", r)] for r in REGIMES])[s_reg[snd]])
            add_str(np.ones(len(err), bool), np.full(len(err), sidx[("qc", "all")]))
            add_str(~qc, np.full(len(err), sidx[("qc", "fail")]))
            add_str(qc, np.where(conv, sidx[("conv", "on")], sidx[("conv", "off")]))
            # D-011 sensitivity: drop the 'fair' BUFKIT sites (10-30 km); GRIB rows are unchanged ('grid')
            add_str(qc & (mq != MAPQ.index("fair")), np.full(len(err), sidx[("bkmap", "good_only")]))

            # ---- conv5
            pli = luts["conv5"][srcc, ptc, lead_c]
            npl = fam["conv5"]["shape"][1]
            cell = np.where(okb & qc & (pli >= 0), (conv.astype(np.int64) * npl + pli) * NVL + vl, -1)
            acc.add("conv5", cell, err)

            # ---- pivot GRIB points per (sounding, lead, vl)  -> pairdiff, spread, bestrank
            li = ctx["grib_lead_idx"][lead_c]
            g = okb & qc & (src == 0) & (li >= 0)
            if g.any():
                key = (snd[g].astype(np.int64) * len(GRIB_LEADS) + li[g]) * NVL + vl[g]
                uk, inv = np.unique(key, return_inverse=True)
                M = np.full((len(uk), 7), np.nan, np.float32)
                M[inv, pt[g]] = err[g]
                kc = np.zeros(len(uk), np.int64); kc[inv] = conv[g]
                kl = (uk // NVL) % len(GRIB_LEADS); kv = uk % NVL
                A = np.abs(M)
                for j, comp in enumerate([1, 2, 3, 4]):
                    dd = A[:, 0] - A[:, comp]
                    c = ((kc * 4 + j) * len(GRIB_LEADS) + kl) * NVL + kv
                    acc.add("pairdiff", np.where(np.isfinite(dd), c, -1), dd)
                if vtype == "agl":
                    lay = VL_LAYER[kv]; vv = VL_VAR[kv]
                    okl = (lay >= 0) & (lay < len(AGL_LAYERS))
                    sp = M[:, 6]
                    sb = np.searchsorted(SPREAD_EDGES_UNITS, sp / RES_OF_VAR[vv], side="right")
                    ok = okl & np.isfinite(sp)
                    for q, col in enumerate([0, 4, 5]):
                        o = ok & np.isfinite(M[:, col])
                        np.add.at(spread[q], (kc[o], kl[o], vv[o], lay[o], sb[o]), A[o, col])
                    o = ok & np.isfinite(M[:, 0])
                    np.add.at(spread[3], (kc[o], kl[o], vv[o], lay[o], sb[o]), 1.0)
                    np.add.at(spread[4], (kc[o], kl[o], vv[o], lay[o], sb[o]), sp[o])
                    o = okl & np.isfinite(A[:, :4]).all(1)
                    br = np.argmin(A[o, :4], axis=1)
                    np.add.at(bestrank, (kc[o], kl[o], vv[o], lay[o], br), 1.0)
                del M, A, uk, inv

            # ---- BUFKIT vs GRIB on pressure levels (identical samples)
            if vtype == "plev":
                bi = ctx["bkg_lead_idx"][lead_c]
                sel = okb & qc & (bi >= 0) & (((src == 0) & ((pt == 0) | (pt == 4))) | ((src == 1) & (pt == 7)))
                if sel.any():
                    col = np.where(src[sel] == 1, 0, np.where(pt[sel] == 0, 1, 2))
                    key = (snd[sel].astype(np.int64) * len(BKG_LEADS) + bi[sel]) * NVL + vl[sel]
                    uk, inv = np.unique(key, return_inverse=True)
                    M = np.full((len(uk), 3), np.nan, np.float32)
                    M[inv, col] = err[sel]
                    ok = np.isfinite(M).all(1)
                    kl = (uk // NVL) % len(BKG_LEADS); kv = uk % NVL
                    for s in range(3):
                        acc.add("bkgrib", np.where(ok, (s * len(BKG_LEADS) + kl) * NVL + kv, -1), M[:, s])
                    acc.add("bkgrib", np.where(ok, (3 * len(BKG_LEADS) + kl) * NVL + kv, -1),
                            np.abs(M[:, 0]) - np.abs(M[:, 1]))

            # ---- layer table
            lsel = ctx["layer_sel"][srcc, ptc, lead_c]
            o = okb & (lsel >= 0)
            lay = VL_LAYER[np.maximum(vl, 0)]
            o &= lay >= 0
            if o.any():
                key = ((snd[o].astype(np.int64) * len(ctx["layer_pl"]) + lsel[o]) * len(VAR_ALL) + var[o]) \
                      * len(LAYERS) + lay[o]
                uk, inv = np.unique(key, return_inverse=True)
                nn = np.bincount(inv); ss = np.bincount(inv, err[o].astype(np.float64))
                # qc / conv / hour / init are per (sounding, profile): take any row
                q1 = np.zeros(len(uk), bool); q1[inv] = qc[o]
                c1 = np.zeros(len(uk), bool); c1[inv] = conv[o]
                h1 = np.zeros(len(uk), np.int8); h1[inv] = hour[o]
                g1 = np.zeros(len(uk), np.int8); g1[inv] = seg[o]
                f1 = np.zeros(len(uk), np.int8); f1[inv] = phase[o]
                m1 = np.zeros(len(uk), np.int8); m1[inv] = mq[o]
                k_lay = uk % len(LAYERS); k_var = (uk // len(LAYERS)) % len(VAR_ALL)
                k_pl = (uk // len(LAYERS) // len(VAR_ALL)) % len(ctx["layer_pl"])
                k_snd = uk // len(LAYERS) // len(VAR_ALL) // len(ctx["layer_pl"])
                keep = nn >= np.ceil(LAYER_MIN_FRAC * LAYER_NLEV[k_lay])
                layer_frames.append(pd.DataFrame({
                    "wmo": s_wmo[k_snd[keep]].astype(np.int32),
                    "nt_min": (s_nt[k_snd[keep]] // (60 * 10**9)).astype(np.int32),
                    "pl": k_pl[keep].astype(np.int16), "var": k_var[keep].astype(np.int8),
                    "layer": k_lay[keep].astype(np.int8), "err": (ss[keep] / nn[keep]).astype(np.float32),
                    "nlev": nn[keep].astype(np.int16), "qc_pass": q1[keep], "model_conv": c1[keep],
                    "hour": h1[keep], "seg": g1[keep], "phase": f1[keep],
                    "mapq": m1[keep]}))
            del wmo, nt, it, lead, level, src, pt_raw, var, hour, err, qc, conv, snd, vl, pt, mq
    res = acc.result()
    if layer_frames:
        lt = pd.concat(layer_frames, ignore_index=True)
        out = ctx["work"] / "layers" / f"{date}.parquet"
        tmp = out.with_suffix(".tmp")
        lt.to_parquet(tmp, index=False, compression="zstd")
        tmp.replace(out)
    return date, res, spread, bestrank, len(n_snd), time.time() - t0


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parse_args_common(ap)
    ap.add_argument("--workers", type=int, default=1, help="parallel dates (each needs ~1-1.5 GB RAM)")
    ap.add_argument("--dates", default=None, help="comma list of valid dates (testing)")
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    work = P["work"]
    dates = {}
    for vt in ("agl", "plev"):
        for d in sorted((P["pairs"] / f"errors_{vt}").glob("valid_date=*")):
            fs = sorted(d.glob("*.parquet"))
            if fs:
                dates.setdefault(d.name.split("=")[1], {})[vt] = fs
    if a.dates:
        keep = set(a.dates.split(","))
        dates = {k: v for k, v in dates.items() if k in keep}
    if not dates:
        raise SystemExit(f"no error partitions under {P['pairs']}")
    dlist = sorted(dates)
    months = sorted({d[:7] for d in dlist})
    bps = [pd.Timestamp(b) for b in cfg["breakpoints_to_test"]]
    segments = [f"S{i+1}" for i in range(len(bps) + 1)]
    fam = build_families(months, segments)
    phase_ns = np.array([pd.Timestamp(p["start"], tz="UTC").value for p in cfg["model_phases"]], np.int64)

    # regimes (observed-sounding classification, D-006/D-411)
    rp = P["pairs"] / "regimes.parquet"
    reg = pd.read_parquet(rp, columns=["wmo", "nominal_time", "regime"]) if rp.exists() else \
        pd.DataFrame(columns=["wmo", "nominal_time", "regime"])
    reg = pd.DataFrame({"wmo": reg.wmo.astype(np.int64),
                        "nt": (pd.to_datetime(reg.nominal_time, utc=True).astype("int64") // 60 // 10**9) * 60 * 10**9,
                        "regime_code": reg.regime.map({r: i for i, r in enumerate(REGIMES)})
                        .fillna(REGIMES.index("unknown")).astype(np.int64)}).drop_duplicates(["wmo", "nt"])
    # corner distance ranks
    gp = pd.read_csv(project_path(cfg["grib"]["out_dir"]) / "station_gridpoints.csv")
    gp = gp[gp.point.isin(CORNERS)].drop_duplicates(["wmo", "point"], keep="last")
    rank = {}
    for w, g in gp.groupby("wmo"):
        g = g.set_index("point").reindex(CORNERS)
        rank[int(w)] = list(np.argsort(np.argsort(g.dist_km.to_numpy(), kind="stable"), kind="stable"))
    layer_pl = [("grib", p, L) for p in ("near1", "interp", "best4") for L in GRIB_LEADS] + \
               [("bufkit", "nearest", L) for L in LAYER_BK_LEADS]
    strata = fam["strata"]["dims"][0][1]
    grib_lead_idx = np.full(NL, -1, np.int64); grib_lead_idx[GRIB_LEADS] = np.arange(len(GRIB_LEADS))
    bkg_lead_idx = np.full(NL, -1, np.int64); bkg_lead_idx[BKG_LEADS] = np.arange(len(BKG_LEADS))
    ctx = {"luts": {k: pl_lut(fam[k]["dims"][-2][1]) for k in ("base", "strata")} |
                   {"conv5": pl_lut(fam["conv5"]["dims"][1][1])},
           "regimes": reg, "rank": rank, "months": months, "segments": segments,
           "bp_ns": np.array([b.value for b in bps], np.int64),
           "phase_ns": phase_ns,
           "sidx": {s: i for i, s in enumerate(strata)}, "grib_lead_idx": grib_lead_idx,
           "bkg_lead_idx": bkg_lead_idx, "layer_pl": layer_pl, "layer_sel": pl_lut(layer_pl), "work": work}

    # fresh work dir (full pass every run)
    for sub in ("daily", "layers"):
        shutil.rmtree(work / sub, ignore_errors=True)
        (work / sub).mkdir(parents=True)
    tot = {k: np.zeros((4, f["ncell"])) for k, f in fam.items()}
    hist = {k: np.zeros((f["ncell"], NHIST), np.int32)
            for k, f in fam.items()}
    spread = np.zeros((5, 2, len(GRIB_LEADS), len(VARS_AGL), len(AGL_LAYERS), NSPREAD))
    bestrank = np.zeros((2, len(GRIB_LEADS), len(VARS_AGL), len(AGL_LAYERS), 4))
    daily = {k: [] for k in fam}
    nsnd_total = 0
    jobs = [(d, dates[d], fam, ctx) for d in dlist]
    t0 = time.time()
    ex = ProcessPoolExecutor(a.workers) if a.workers > 1 else None
    it = ex.map(process_day, jobs) if ex else map(process_day, jobs)
    for i, (date, res, sp, br, nsnd, sec) in enumerate(it):
        nsnd_total += nsnd
        spread += sp; bestrank += br
        for k, r in res.items():
            tot[k][:, r["idx"]] += r["tot"]
            hc = r["hk"] // NHIST, r["hk"] % NHIST
            np.add.at(hist[k], hc, r["hc"])
            np.savez(work / "daily" / f"{k}_{date}.npz", idx=r["idx"].astype(np.int32),
                     n=r["tot"][0].astype(np.float32), s=r["tot"][1].astype(np.float32))
        print(f"[reduce] {i+1}/{len(jobs)} {date}: {nsnd} soundings, {sec:.0f}s "
              f"(elapsed {(time.time()-t0)/60:.1f} min)", flush=True)
    if ex:
        ex.shutdown()
    for k in fam:
        np.save(work / f"tot_{k}.npy", tot[k])
        np.save(work / f"hist_{k}.npy", hist[k])
    np.save(work / "spread.npy", spread); np.save(work / "bestrank.npy", bestrank)
    meta = {"version": ANALYSIS_VERSION, "pairs_dir": str(P["pairs"]), "dates": dlist,
            "first_date": dlist[0], "last_date": dlist[-1], "n_dates": len(dlist), "months": months,
            "segments": segments, "breakpoints": [str(b) for b in bps], "phases": cfg["model_phases"],
            "families": {k: {"dims": [(n, [list(x) if isinstance(x, tuple) else x for x in lab])
                                      for n, lab in f["dims"] if n != "vl"], "shape": f["shape"]}
                         for k, f in fam.items()},
            "layer_pl": layer_pl, "var_all": VAR_ALL, "mapq": MAPQ, "regimes": REGIMES, "hours": HOURS,
            "spread_edges_units": SPREAD_EDGES_UNITS.tolist(), "bkg_leads": BKG_LEADS,
            "n_soundings_date_sum": nsnd_total, "created_utc": pd.Timestamp.utcnow().isoformat()}
    save_json(meta, work / "reduce_meta.json")
    print(f"[reduce] done: {len(dlist)} dates in {(time.time()-t0)/60:.1f} min -> {work}")


if __name__ == "__main__":
    main()
