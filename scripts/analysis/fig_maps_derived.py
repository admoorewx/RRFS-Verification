"""Spatial maps of per-station bias in derived sounding parameters (CAPE, CIN, shear, SRH, lapse rates, ...).

Companion to fig_maps.py (base variables). Same sample as fig_derived.py (QC-pass RAOBs without a suspect surface
pressure; poor-mapping BUFKIT sites dropped) and the same symbols as the base-variable maps.

  maps/map_derived_<group>_<source>-<point>_<subset>.png
        rows = parameters of one group, cols = leads 12/24/48/72 h; one colour scale per row (shared across
        leads). Colour = mean bias (model − obs), symbol area ~ n, black ring = Wilcoxon p < 0.05,
        grey "x" = n < MIN_N_MAP (bias not shown).
        Groups: instability (ML/MUCAPE), inhibition (ML/MUCIN), kinematics (0-1/0-6 km shear,
        0-1/0-3 km SRH), thermo (lapse rates, PW, LCL, freezing level).
        Subsets: all soundings; and, for instability and inhibition, convective environments
        (observed OR forecast MUCAPE >= threshold, the least one-sided selection; see fig_derived.py).
  tables/station_derived_stats.csv   per station x source x point x lead x subset x parameter: n, bias, MAE, p.
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy import stats

import fig_derived as FD
import fig_maps as FM
from an_common import (FEATURED_LEADS, POINT_LABEL, SOURCE_LABEL, TEXT2, cape_thr, diverging_cmap, load_json,
                       parse_args_common, paths, project_path, stamp)

plt = FM.plt
SOURCES = [("grib", "interp"), ("bufkit", "nearest")]
GROUPS = {   # key: (title, params)
    "instability": ("CAPE", ["mlcape", "mucape"]),      # no SB parcel (D-022)
    "inhibition": ("CIN", ["mlcin", "mucin"]),
    "kinematics": ("Shear and storm-relative helicity", ["shear_0_1km_ms", "shear_0_6km_ms",
                                                          "srh_0_1km_m2s2", "srh_0_3km_m2s2"]),
    "thermo": ("Lapse rates, moisture and heights", ["lr_0_3km_ckm", "lr_700_500_ckm", "pw_mm",
                                                     "sb_lcl_agl_m", "fzl_agl_m"]),
}
CONV_GROUPS = ["instability", "inhibition"]          # also mapped for convective environments
GROUP_NOTE = {
    "inhibition": "CIN is negative (0 = none): a positive bias means weaker inhibition in the model.",
    "instability": "",
    "kinematics": "",
    "thermo": "",
}


def station_stats(d, subsets):
    """Per-station bias of every parameter; subsets = [(key, column or None)]."""
    rows = []
    d = d[d.lead_h.isin(FEATURED_LEADS)]
    for sub, col in subsets:
        dd = d if col is None else d[d[col]]
        for (src, pt, L, wmo), g in dd.groupby(["source", "point2", "lead_h", "wmo"], observed=True):
            for p in FD.PARAMS:
                e = g[f"d_{p}"].to_numpy(float)
                e = e[np.isfinite(e) & np.isfinite(g[f"obs_{p}"].to_numpy(float))]
                n = len(e)
                if n == 0:
                    continue
                try:
                    pw = stats.wilcoxon(e).pvalue if n >= 10 and np.any(e != 0) else np.nan
                except ValueError:
                    pw = np.nan
                rows.append(dict(source=src, point=pt, lead_h=L, subset=sub, param=p, wmo=wmo, n=n,
                                 bias=e.mean(), median_err=np.median(e), mae=np.abs(e).mean(), p_wilcoxon=pw))
    return pd.DataFrame(rows)


def nice(v):
    """Round a colour-scale limit to 2 significant figures."""
    if not np.isfinite(v) or v <= 0:
        return 1.0
    m = 10 ** np.floor(np.log10(v))
    return float(np.ceil(v / m * 10) / 10 * m)


def derived_map(st, stations, group, source, point, subset, sub_label, meta, outdir):
    gtitle, params = GROUPS[group]
    d0 = st[(st.source == source) & (st.point == point) & (st.subset == subset) & st.param.isin(params)]
    leads = [L for L in FEATURED_LEADS if (d0.lead_h == L).any()]
    if d0.empty or not leads:
        return None
    d0 = d0.merge(stations[["wmo", "lat", "lon"]], on="wmo", how="inner")
    nref = d0.n.max()
    P, PC = FM.proj()
    cmap = diverging_cmap()
    nr, nc = len(params), len(leads)
    W, H = 3.2 * nc + 1.6, 1.95 * nr + 1.0
    fig, axs = plt.subplots(nr, nc, figsize=(W, H), subplot_kw={"projection": P}, squeeze=False)
    top_in, bot_in = 0.75, 0.35
    fig.subplots_adjust(top=1 - top_in / H, bottom=bot_in / H, hspace=0.06, wspace=0.03, left=0.04,
                        right=1 - 1.25 / W)
    for i, p in enumerate(params):
        name, unit = FD.PARAMS[p]
        dp = d0[d0.param == p]
        big = dp[dp.n >= FM.MIN_N_MAP]
        vmax = nice(np.nanpercentile(np.abs(big.bias), 95)) if len(big) else 1.0
        sc = None
        for j, L in enumerate(leads):
            ax = axs[i, j]
            FM.basemap(ax)
            d = dp[dp.lead_h == L]
            small, ok = d[d.n < FM.MIN_N_MAP], d[d.n >= FM.MIN_N_MAP]
            ax.scatter(small.lon, small.lat, marker="x", s=22, c="#888888", lw=1.0, transform=PC, zorder=4)
            sig = (ok.p_wilcoxon < 0.05).to_numpy()
            sc = ax.scatter(ok.lon, ok.lat, c=ok.bias, s=FM.size_of(ok.n, nref), cmap=cmap, vmin=-vmax, vmax=vmax,
                            edgecolors=np.where(sig, "#191919", "#ffffff"), linewidths=np.where(sig, 0.9, 0.4),
                            transform=PC, zorder=3)
            if i == 0:
                ax.set_title(f"{L} h", fontsize=10)
            if j == 0:
                ax.text(-0.04, 0.5, name, transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=9)
            ax.text(0.01, 0.02, f"{len(ok)} stn", transform=ax.transAxes, fontsize=6.5, color=TEXT2)
        if sc is not None:     # one colour bar per row, right of the last lead
            b = axs[i, -1].get_position()
            cax = fig.add_axes([b.x1 + 0.25 / W, b.y0 + 0.1 * b.height, 0.12 / W, 0.8 * b.height])
            cb = fig.colorbar(sc, cax=cax, extend="both")
            cb.set_label(f"bias ({unit})", fontsize=8)
            cb.ax.tick_params(labelsize=7)
    fig.text(0.01, 1 - 0.28 / H, f"{gtitle} bias by station: {SOURCE_LABEL.get(source, source)} "
             f"{POINT_LABEL.get(point, point)}, {sub_label}", fontsize=12, fontweight="bold", va="bottom")
    note = (f"Model − obs, mean per station. Symbol area ~ n soundings (max {int(nref)}); black ring: Wilcoxon "
            f"p<0.05; grey ×: n<{FM.MIN_N_MAP} (bias not shown). {GROUP_NOTE[group]}").strip()
    fig.text(0.01, 1 - 0.52 / H, note, fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = outdir / f"map_derived_{group}_{source}-{point}_{subset}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    ap.add_argument("--min-n-map", type=int, default=FM.MIN_N_MAP, help="grey x marker below this n (D-503)")
    a = ap.parse_args()
    FM.MIN_N_MAP = a.min_n_map
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "maps"; od.mkdir(exist_ok=True)
    stations = pd.read_csv(project_path(cfg["stations_file"]))
    thr = cape_thr(cfg)
    conv_key = f"any_mucape_ge{thr:g}"
    conv_label = f"convective environments (RAOB or forecast MUCAPE ≥ {thr:g} J/kg)"
    d = FD.load(P, cfg)
    d = d[[(s, p) in SOURCES for s, p in zip(d.source, d.point2)]]
    st = station_stats(d, [("all", None), (conv_key, f"sub_{conv_key}")])
    st.to_csv(P["tab"] / "station_derived_stats.csv", index=False)
    made = []
    for source, point in SOURCES:
        for group in GROUPS:
            made.append(derived_map(st, stations, group, source, point, "all", "all QC-pass soundings", meta, od))
        for group in CONV_GROUPS:
            made.append(derived_map(st, stations, group, source, point, conv_key, conv_label, meta, od))
    print(f"[fig_maps_derived] {len(st)} station rows, {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
