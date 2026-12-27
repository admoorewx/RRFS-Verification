"""Shared settings and helpers for the analysis stage (Phase 4; decisions D-500..D-599).

Everything that more than one analysis script needs lives here: paths, the variable / level / layer
universe, chart styling (colour-blind-safe palette, diverging map centred on 0), and the two statistical
engines used everywhere:

* ``wilcoxon_from_hist``: two-sided Wilcoxon signed-rank test (normal approximation with tie correction)
  computed from signed, binned |error| counts, so the test can be accumulated in one streaming pass over
  ~10^9 error rows (D-502).
* ``day_block_bootstrap``: day-block bootstrap of a mean from per-day sums (D-501).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.common import model as M  # noqa: E402
from scripts.common.config import load_config, project_path  # noqa: E402

_CFG = load_config()
MODEL = _CFG["model"]            # the active model profile (config/models/<id>.yaml, D-016)
MODEL_NAME = MODEL["name"]

ANALYSIS_VERSION = "1.0"

# ----------------------------------------------------------------------------- paths
def paths(pairs_dir=None, out_dir=None, work_dir=None, report_dir=None, obs_dir=None):
    cfg = load_config()
    p = {
        "pairs": Path(pairs_dir) if pairs_dir else project_path(cfg["pairs"]["out_dir"]),
        "out": Path(out_dir) if out_dir else project_path(cfg["paths"]["outputs_dir"]) / "analysis",
        "work": Path(work_dir) if work_dir else project_path(cfg["paths"]["analysis_work_dir"]),
        "report": Path(report_dir) if report_dir else project_path(cfg["paths"]["report_file"]).parent,
        "obs": Path(obs_dir) if obs_dir else project_path(cfg["obs"]["processed_dir"]),
    }
    p["report_file"] = p["report"] / Path(cfg["paths"]["report_file"]).name
    p["fig"] = p["out"] / "figures"
    p["tab"] = p["out"] / "tables"
    for k in ("out", "work", "report", "fig", "tab"):
        p[k].mkdir(parents=True, exist_ok=True)
    return cfg, p


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, default=str))


def load_json(path):
    return json.loads(Path(path).read_text())


# ----------------------------------------------------------------------------- universe
VARS_AGL = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms", "wdir_deg", "u_ms", "v_ms"]
VARS_PLEV = VARS_AGL + ["hght_m"]
VAR_LABEL = {
    "temp_c": ("Temperature", "°C"), "dwpt_c": ("Dewpoint", "°C"), "mixr_gkg": ("Mixing ratio", "g/kg"),
    "wspd_ms": ("Wind speed", "m/s"), "wdir_deg": ("Wind direction", "°"), "u_ms": ("u wind", "m/s"),
    "v_ms": ("v wind", "m/s"), "hght_m": ("Geopotential height", "m"),
}
# quantisation step for the Wilcoxon histograms (D-502): at or below instrument/reporting resolution
VAR_RES = {"temp_c": 0.1, "dwpt_c": 0.1, "mixr_gkg": 0.05, "wspd_ms": 0.2, "wdir_deg": 2.0,
           "u_ms": 0.2, "v_ms": 0.2, "hght_m": 2.0}

AGL_LEVELS = np.arange(0, 16001, 100)                       # config vertical.agl_heights_m
PLEV_LEVELS = np.array([1000, 975, 950, 925, 900, 875, 850, 825, 800, 775, 750, 700, 650, 600, 550, 500,
                        450, 400, 350, 300, 250, 200, 150, 100])

# vertical-variable universe "VL": (vtype, var, level). AGL first, then plev.
VL = [("agl", v, int(z)) for v in VARS_AGL for z in AGL_LEVELS] + \
     [("plev", v, int(p)) for v in VARS_PLEV for p in PLEV_LEVELS]
NVL = len(VL)
VL_OFF_AGL = {v: i * len(AGL_LEVELS) for i, v in enumerate(VARS_AGL)}
_n_agl = len(VARS_AGL) * len(AGL_LEVELS)
VL_OFF_PLEV = {v: _n_agl + i * len(PLEV_LEVELS) for i, v in enumerate(VARS_PLEV)}
PLEV_LUT = np.full(1101, -1, np.int32)
PLEV_LUT[PLEV_LEVELS] = np.arange(len(PLEV_LEVELS))

# layers for the per-sounding layer table, maps and summary tables (D-505)
# Sounding analysis starts at 100 m AGL (D-022): the screen level (model 2 m / 10 m, RAOB surface ob) is verified
# separately in the surface analysis (fig_surface.py), and the pairing no longer writes model errors below the lowest
# native model level. The first layer is therefore 100-1000 m.
SOUNDING_MIN_AGL_M = 100
LAYERS = [  # name, vtype, lo, hi (AGL m, inclusive lo for the first layer) or plev hPa
    ("0.1-1km", "agl", SOUNDING_MIN_AGL_M, 1000), ("1-3km", "agl", 1000, 3000), ("3-6km", "agl", 3000, 6000),
    ("6-10km", "agl", 6000, 10000), ("10-16km", "agl", 10000, 16000),
    ("925hPa", "plev", 925, 925), ("850hPa", "plev", 850, 850), ("700hPa", "plev", 700, 700),
    ("500hPa", "plev", 500, 500), ("300hPa", "plev", 300, 300), ("250hPa", "plev", 250, 250),
]
LAYER_NAMES = [x[0] for x in LAYERS]
LAYER_MIN_FRAC = 0.5      # a sounding's AGL layer mean needs >= half of the layer's 100-m levels

GRIB_LEADS = [int(x) for x in MODEL["grib"]["leads"]]          # profile grib.leads (RRFS: D-012)
FEATURED_LEADS = [L for L in (12, 24, 48, 72) if L in GRIB_LEADS]
BUFKIT_ON = bool(MODEL.get("bufkit", {}).get("enabled", False))
BUFKIT_LEADS_MAX = int(MODEL["bufkit"]["max_lead_h"]) if BUFKIT_ON else 0
PHASE_NAMES = [p["name"] for p in _CFG.get("model_phases", [])]   # profile phases, in time order
GRIB_POINTS = ["near1", "near2", "near3", "near4", "interp", "best4", "spread4"]
POINT_LABEL = {"near1": "Nearest corner", "near2": "2nd-nearest corner", "near3": "3rd-nearest corner",
               "near4": "Farthest corner", "interp": "Bilinear interp", "best4": "Best-of-4 (oracle)",
               "spread4": "4-corner spread", "nearest": "BUFKIT point"}
SOURCE_LABEL = {M.GRIB: MODEL["grib"].get("label", "GRIB"),
                M.BUFKIT: MODEL.get("bufkit", {}).get("label", "BUFKIT"),
                M.BUFKIT_TM: MODEL.get("bufkit", {}).get("label", "BUFKIT") + " (time-matched)"}

# ----------------------------------------------------------------------------- styling (dataviz skill)
# categorical slots in fixed order (reference palette, validated adjacent-pair CVD-safe)
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT1, TEXT2, GRID, SURFACE = "#191919", "#666666", "#e3e3e3", "#ffffff"
# featured leads get the first categorical slots; the others are recessive greys (thin lines)
LEAD_COLOR = {12: CAT[0], 24: CAT[1], 48: CAT[2], 72: CAT[6], 1: "#d0d0d0", 3: "#bdbdbd", 6: "#a3a3a3",
              36: "#8a8a8a", 84: "#6e6e6e", 0: "#555555"}
# fixed slot order (validated with the dataviz skill's validate_palette.js: all checks pass; contrast WARN on
# slots 2-5 -> every chart carries a legend and the numbers are in CSV tables)
POINT_COLOR = {"near1": CAT[0], "interp": CAT[1], "best4": CAT[2], "near2": CAT[3], "near3": CAT[4],
               "near4": CAT[5], "nearest": CAT[6]}
DIVERGING = ["#0e3d7e", "#2370cd", "#6aabf1", "#b6d5f8", "#efefef", "#f9c0bf", "#f2817f", "#d63a3b",
             "#8f1d1e"]   # blue <-> red, neutral grey midpoint (model too low = blue, too high = red)


def setup_mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 150, "savefig.bbox": "tight", "font.size": 9,
        "axes.edgecolor": "#bbbbbb", "axes.labelcolor": TEXT1, "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "xtick.color": TEXT2, "ytick.color": TEXT2, "text.color": TEXT1, "lines.linewidth": 2.0,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    })
    return plt


def diverging_cmap(n=None):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("verif_div", DIVERGING, N=n or 256)


PRELIM_STAMP = "PRELIMINARY - partial data"

# Convective-environment subsets of the derived-parameter statistics (D-014): (CAPE parameter, selected on).
# Threshold = config pairs.regimes.preconv_mlcape (500 J/kg, Laflin 2013 / D-411) for both MLCAPE and MUCAPE.
CAPE_SUBSET_DEFS = [("mlcape", "obs"), ("mlcape", "fcst"), ("mucape", "obs"), ("mucape", "fcst"),
                    ("mlcape", "any"), ("mucape", "any")]
_CAPE_WHO = {"obs": "observed", "fcst": "forecast", "any": "observed or forecast"}


def cape_thr(cfg):
    return float(cfg["pairs"]["regimes"].get("preconv_mlcape", 500.0))


def cape_subsets(thr):
    """[(key, label, who)] for the convective-environment subsets at threshold thr (J/kg); first = obs MLCAPE."""
    return [(f"{who}_{p}_ge{thr:g}", f"{_CAPE_WHO[who]} {p[:2].upper()}CAPE ≥ {thr:g} J/kg", who)
            for p, who in CAPE_SUBSET_DEFS]
MIN_DAYS_CI = 10    # fewer independent days -> no bootstrap CI / no "significant" (D-501)


def titles(fig, title, subtitle=None):
    """Title (and grey subtitle) above the top edge of the figure; savefig(bbox_inches='tight') keeps them."""
    fig.text(0.01, 1.0 + (0.035 if subtitle else 0.0), title, fontsize=11, fontweight="bold", va="bottom")
    if subtitle:
        fig.text(0.01, 1.0, subtitle, fontsize=7.5, color=TEXT2, va="bottom")


def stamp(fig, meta, y=-0.01):
    """Footer on every figure: data window + preliminary flag (so a figure never travels without it)."""
    txt = f"{MODEL_NAME} sounding verification | data {meta.get('first_date','?')} to {meta.get('last_date','?')}"
    if meta.get("preliminary", True):
        txt += f" | {PRELIM_STAMP}"
    fig.text(0.995, y, txt, ha="right", va="top", fontsize=6.5, color=TEXT2)


# ----------------------------------------------------------------------------- Wilcoxon from histograms
_EDGE_UNITS = np.concatenate([np.arange(0.5, 25.0, 1.0), np.geomspace(32, 1000, 15)])  # 40 edges
NBIN_ABS = len(_EDGE_UNITS)          # |e| bins 1..40 (bin 0 = "zero": |e| < res/2)
NHIST = 2 * NBIN_ABS + 1             # 0 zero, 1..40 positive, 41..80 negative


def hist_bin(err, res):
    """Signed histogram bin of each error. res may be an array (per row)."""
    a = np.abs(err) / res
    k = np.searchsorted(_EDGE_UNITS, a, side="right")       # 0 if a < 0.5
    k = np.minimum(k, NBIN_ABS)
    return np.where(k == 0, 0, np.where(err > 0, k, k + NBIN_ABS)).astype(np.int64)


def wilcoxon_from_hist(h):
    """Two-sided Wilcoxon signed-rank p-values from signed |e| histograms.

    h: (ncell, NHIST) counts. Zeros (bin 0) are dropped (Wilcoxon's original zero method, as scipy's default).
    Values inside one |e| bin are ties (mid-ranks) - equivalent to running the exact test on errors rounded to the
    bin, a monotone transform of |e|, so the test stays valid (D-502). Normal approximation with tie correction.
    Returns (p, n_nonzero, z).
    """
    from scipy.stats import norm
    h = np.asarray(h, dtype=np.float64)
    pos, neg = h[:, 1:NBIN_ABS + 1], h[:, NBIN_ABS + 1:]
    tot = pos + neg
    n = tot.sum(1)
    cum = np.cumsum(tot, 1) - tot                      # ranks below this bin
    mid = cum + (tot + 1) / 2.0
    wplus = (pos * mid).sum(1)
    mean = n * (n + 1) / 4.0
    var = n * (n + 1) * (2 * n + 1) / 24.0 - (tot ** 3 - tot).sum(1) / 48.0
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (wplus - mean) / np.sqrt(var)
        p = 2 * norm.sf(np.abs(z))
    p = np.where(n >= 10, p, np.nan)                   # too few for the normal approximation
    return p, n, z


# ----------------------------------------------------------------------------- day-block bootstrap
def day_weights(ndays, B=1000, seed=20261207):
    """(ndays, B) multinomial resampling counts: each replicate draws ndays days with replacement.

    The same day draws are used for every cell (level, variable, stratum), which keeps the vertical and
    between-variable correlation of the replicates intact (D-501)."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, ndays, size=(B, ndays))
    W = np.zeros((ndays, B), np.float32)
    for b in range(B):
        W[:, b] = np.bincount(idx[b], minlength=ndays)
    return W


def day_block_bootstrap(S, N, W, chunk=20000):
    """Percentile CI of the mean from per-day sums.

    S, N: (ndays, ncell) per-day sum of errors and counts (dense float32 or scipy.sparse CSC/CSR).
    W: (ndays, B) day weights. Returns lo, hi (2.5/97.5 %) and the bootstrap SE of the mean."""
    import scipy.sparse as sp
    ncell = S.shape[1]
    lo = np.full(ncell, np.nan); hi = np.full(ncell, np.nan); se = np.full(ncell, np.nan)
    Wt = W.T.astype(np.float64)
    for a in range(0, ncell, chunk):
        b = min(a + chunk, ncell)
        s = S[:, a:b]; n = N[:, a:b]
        if sp.issparse(s):
            s = s.toarray(); n = n.toarray()
        sb = Wt @ s.astype(np.float64)                # (B, chunk)
        nb = Wt @ n.astype(np.float64)
        with np.errstate(invalid="ignore", divide="ignore"):
            m = sb / nb
        m[nb == 0] = np.nan
        ok = np.isfinite(m).sum(0) > 0.9 * m.shape[0]
        if ok.any():
            q = np.nanpercentile(m[:, ok], [2.5, 97.5], axis=0)
            lo[a:b][ok], hi[a:b][ok] = q[0], q[1]
            se[a:b][ok] = np.nanstd(m[:, ok], axis=0)
    return lo, hi, se


def fmt(x, nd=2):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:+.{nd}f}" if nd >= 0 else f"{x}"


def parse_args_common(ap):
    """Directory overrides shared by every analysis script (defaults come from the model profile)."""
    ap.add_argument("--pairs-dir", default=None, help="pairs dir (default: config pairs.out_dir)")
    ap.add_argument("--out-dir", default=None, help="figures/tables dir (default: <profile outputs_dir>/analysis)")
    ap.add_argument("--work-dir", default=None, help="intermediate sums (default: profile analysis_work_dir)")
    ap.add_argument("--report-dir", default=None, help="report dir (default: folder of profile report_file)")
    ap.add_argument("--obs-dir", default=None, help="obs processed dir, for sample-size tables")
    return ap
