"""Spatial maps of per-station bias (deliverable 3) and the station sample-size map (deliverable 6).

No regions are defined (user decision D-005): every statistic is per station.

  maps/map_bias_<source>-<point>_<var>.png   rows = layers (0-1 km AGL, 850, 700, 500, 250 hPa), cols = leads
                                             12/24/48/72 h. Colour = bias (diverging, centred on 0), symbol area ~ n,
                                             black ring = Wilcoxon p < 0.05; stations with n < MIN_N_MAP drawn as
                                             small hollow grey circles (insufficient sample).
  maps/map_stations_sample_size.png          QC-pass RAOB count and share of 18Z launches per station.
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from an_common import (FEATURED_LEADS, POINT_LABEL, SOURCE_LABEL, TEXT2, VAR_LABEL, diverging_cmap, load_json,
                       parse_args_common, paths, project_path, setup_mpl, stamp)

MIN_N_MAP = 20          # D-503
MAP_LAYERS = ["0-1km", "850hPa", "700hPa", "500hPa", "250hPa"]
MAP_VARS = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
plt = setup_mpl()


def basemap(ax):
    import cartopy.feature as cfeature
    ax.set_extent([-121, -71, 23, 50])
    ax.add_feature(cfeature.STATES.with_scale("50m"), lw=0.3, edgecolor="#bbbbbb")
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), lw=0.4, edgecolor="#999999")
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), lw=0.4, edgecolor="#999999")


def proj():
    import cartopy.crs as ccrs
    return ccrs.LambertConformal(central_longitude=-97.5, standard_parallels=(38.5, 38.5)), ccrs.PlateCarree()


def size_of(n, nref):
    return 6 + 70 * np.sqrt(np.clip(n / max(nref, 1), 0, 1))


def bias_map(stn, stations, source, point, var, meta, outdir):
    d0 = stn[(stn.source == source) & (stn.point == point) & (stn.variable == var)]
    leads = [L for L in FEATURED_LEADS if (d0.lead_h == L).any()]
    if d0.empty or not leads:
        return None
    d0 = d0.merge(stations[["wmo", "lat", "lon"]], on="wmo", how="inner")
    big = d0[d0.n >= MIN_N_MAP]
    vmax = np.nanpercentile(np.abs(big.bias), 95) if len(big) else np.nanpercentile(np.abs(d0.bias), 95)
    vmax = float(np.round(vmax, 1) or 0.1) if np.isfinite(vmax) else 1.0
    nref = d0.n.max()
    P, PC = proj()
    cmap = diverging_cmap()
    fig, axs = plt.subplots(len(MAP_LAYERS), len(leads), figsize=(3.2 * len(leads) + 0.8, 2.2 * len(MAP_LAYERS)),
                            subplot_kw={"projection": P}, squeeze=False)
    sc = None
    for i, lay in enumerate(MAP_LAYERS):
        for j, L in enumerate(leads):
            ax = axs[i, j]
            basemap(ax)
            d = d0[(d0.layer_name == lay) & (d0.lead_h == L)]
            small, ok = d[d.n < MIN_N_MAP], d[d.n >= MIN_N_MAP]
            ax.scatter(small.lon, small.lat, s=8, facecolors="none", edgecolors="#aaaaaa", lw=0.6, transform=PC)
            sig = ok.p_wilcoxon < 0.05
            sc = ax.scatter(ok.lon, ok.lat, c=ok.bias, s=size_of(ok.n, nref), cmap=cmap, vmin=-vmax, vmax=vmax,
                            edgecolors=np.where(sig, "#191919", "#ffffff"), linewidths=np.where(sig, 0.9, 0.4),
                            transform=PC, zorder=3)
            if i == 0:
                ax.set_title(f"{L} h", fontsize=10)
            if j == 0:
                ax.text(-0.04, 0.5, lay, transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=9)
            ax.text(0.01, 0.02, f"{len(ok)} stn", transform=ax.transAxes, fontsize=6.5, color=TEXT2)
    name, unit = VAR_LABEL[var]
    fig.subplots_adjust(top=0.92, bottom=0.07, hspace=0.06, wspace=0.03, left=0.05, right=0.99)
    if sc is not None:
        cax = fig.add_axes([0.3, 0.035, 0.4, 0.011])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal", extend="both")
        cb.set_label(f"{name} bias, model − obs ({unit})")
    fig.text(0.01, 0.975, f"{name} bias by station: {SOURCE_LABEL.get(source, source)} "
             f"{POINT_LABEL.get(point, point)} (QC-pass RAOBs)", fontsize=12, fontweight="bold", va="bottom")
    fig.text(0.01, 0.955, f"Symbol area ~ n soundings (max {int(nref)}); black ring: Wilcoxon p<0.05 "
             f"(per-sounding layer means); hollow grey: n<{MIN_N_MAP}.", fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = outdir / f"map_bias_{source}-{point}_{var}.png"
    fig.savefig(out); plt.close(fig)
    return out


def sample_map(counts, meta, outdir):
    if counts is None or counts.empty:
        return None
    from matplotlib.colors import LinearSegmentedColormap
    seq = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"])
    P, PC = proj()
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2), subplot_kw={"projection": P})
    for ax, col, title, cm in [(axs[0], "n_qc_pass", "QC-pass soundings", seq),
                               (axs[1], "frac_18z", "Share of launches at 18Z", seq)]:
        basemap(ax)
        d = counts.dropna(subset=[col])
        sc = ax.scatter(d.lon, d.lat, c=d[col], s=size_of(d.n_total, counts.n_total.max()), cmap=cm,
                        edgecolors="#555555", linewidths=0.4, transform=PC, zorder=3)
        fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.04, pad=0.03, aspect=40).set_label(title)
        z = counts[counts.n_total == 0]
        ax.scatter(z.lon, z.lat, marker="x", s=14, c="#999999", transform=PC, lw=0.8)
        ax.set_title(title)
    fig.suptitle("RAOB sample by station (symbol area ~ all launches; x = no data in period)", x=0.01, ha="left")
    stamp(fig, meta)
    out = outdir / "map_stations_sample_size.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    global MIN_N_MAP
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    ap.add_argument("--min-n-map", type=int, default=MIN_N_MAP, help="hollow marker below this n (D-503)")
    a = ap.parse_args()
    MIN_N_MAP = a.min_n_map
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "maps"; od.mkdir(exist_ok=True)
    stations = pd.read_csv(project_path(cfg["stations_file"]))
    stn = pd.read_parquet(P["work"] / "station_layer_stats.parquet")
    made = []
    for source, point in [("grib3km", "interp"), ("grib3km", "near1"), ("bufkit_aws", "nearest")]:
        for v in MAP_VARS:
            made.append(bias_map(stn, stations, source, point, v, meta, od))
    cp = P["tab"] / "obs_counts_by_station.csv"
    counts = pd.read_csv(cp) if cp.exists() else None
    made.append(sample_map(counts, meta, od))
    print(f"[fig_maps] {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
