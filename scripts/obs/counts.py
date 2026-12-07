#!/usr/bin/env python
"""Sounding counts before/after QC by station, launch hour and month, plus a station map.

Reads  data/processed/obs/soundings_meta.parquet (after qc.py), config/stations.csv, data/raw/obs/manifest.csv
Writes data/processed/obs/counts_by_station.csv, counts_by_hour.csv, counts_by_nominal_hour.csv,
       counts_by_month.csv, counts_by_phase.csv, counts_flags_by_station.csv
       logbook/obs_counts.md, outputs/obs/station_counts_map.png

Launch-hour classes: "00", "12", "special" (all other nominal hours). Nominal 18Z is listed separately in
counts_by_nominal_hour.csv because some sites replaced 12Z with 18Z for weeks (logbook D-104).
"""
from __future__ import annotations

import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, project_path  # noqa: E402

FLAGS = ["qc_partial", "qc_gap", "qc_low_trunc", "qc_superadiabatic", "qc_temp_spike", "qc_dwpt_spike",
         "qc_wind_bad", "qc_sfc_bad", "qc_time_bad", "qc_duplicate", "qc_deep_sat", "qc_ascent_anom"]


def hour_class(h):
    return "00" if h == 0 else ("12" if h == 12 else "special")


def phase_of(t, phases):
    for p in phases:
        s = pd.Timestamp(p["start"], tz="UTC")
        e = (pd.Timestamp(p["end"], tz="UTC") + pd.Timedelta(days=1)) if p.get("end") else None
        if t >= s and (e is None or t < e):
            return p["name"]
    return "pre"


def tally(df, by):
    g = df.groupby(by, observed=True)
    out = pd.DataFrame({"n_total": g.size(), "n_qc_pass": g["qc_pass"].sum(), "n_data_ok": g["qc_data_ok"].sum(),
                        "n_env_ok": g["qc_env_ok"].sum()})
    out["pct_pass"] = (100 * out.n_qc_pass / out.n_total).round(1)
    return out


def inventory_counts(cfg, st):
    """Launches listed in the UWyo inventories inside the period (what exists, before download/QC)."""
    import json
    from scripts.common.config import period
    start, end = period(cfg)
    s0, e0 = start.replace(tzinfo=None), end.replace(tzinfo=None)
    inv_dir = project_path(cfg["obs"].get("raw_dir", "data/raw/obs")) / "_inventory"
    ver = set(st.loc[st["verified"].astype(str).str.lower() == "true", "wmo"])
    rows = []
    for f in inv_dir.glob("*.json"):
        d = json.loads(f.read_text())
        if d["wmo"] not in ver:
            continue
        for t, src in d["launches"]:
            t = datetime.fromisoformat(t)
            if s0 <= t <= e0:
                rows.append((d["wmo"], t, src))
    inv = pd.DataFrame(rows, columns=["wmo", "nominal_time", "src"]).drop_duplicates(["wmo", "nominal_time"])
    inv["hour_class"] = inv.nominal_time.dt.hour.map(hour_class)
    inv["month"] = inv.nominal_time.dt.strftime("%Y-%m")
    return inv


def main():
    cfg = load_config()
    proc = project_path(cfg["obs"].get("processed_dir", "data/processed/obs"))
    st = pd.read_csv(project_path(cfg["stations_file"]), dtype={"wmo": str})
    inv = inventory_counts(cfg, st)
    inv_st = inv.groupby(["wmo", "hour_class"]).size().unstack(fill_value=0)
    inv_st["total"] = inv_st.sum(axis=1)
    inv_st = st[["wmo", "icao"]].merge(inv_st.reset_index(), on="wmo").sort_values("icao")
    inv_st.to_csv(proc / "counts_inventory_by_station.csv", index=False)
    inv_h = inv.groupby(inv.nominal_time.dt.hour).size().rename("n_listed").rename_axis("nominal_hour").reset_index()
    inv_h.to_csv(proc / "counts_inventory_by_nominal_hour.csv", index=False)
    inv_m = inv.groupby(["month", "hour_class"]).size().unstack(fill_value=0).reset_index()
    inv_m.to_csv(proc / "counts_inventory_by_month.csv", index=False)
    m = pd.read_parquet(proc / "soundings_meta.parquet")
    m["hour_class"] = m["nominal_hour"].map(hour_class)
    m["month"] = m["nominal_time"].dt.strftime("%Y-%m")
    m["phase"] = m["nominal_time"].map(lambda t: phase_of(t, cfg["model_phases"]))

    # by station x hour class (wide)
    s = tally(m, ["wmo", "hour_class"]).unstack("hour_class").fillna(0).astype(int)
    s.columns = [f"{a}_{b}" for a, b in s.columns]
    tot = tally(m, ["wmo"])
    bys = st[["wmo", "icao", "name", "lat", "lon", "verified"]].merge(
        tot.reset_index(), on="wmo", how="left").merge(s.reset_index(), on="wmo", how="left")
    keep = [c for c in bys.columns if not c.startswith(("n_data_ok_", "n_env_ok_", "pct_pass_"))]
    bys = bys[keep]
    # synoptic slots with no launch in the UWyo inventory (from the fetch manifest)
    man_p = project_path(cfg["obs"].get("raw_dir", "data/raw/obs")) / "manifest.csv"
    if man_p.exists():
        man = pd.read_csv(man_p, dtype={"wmo": str, "nominal_time": str})
        man = man.drop_duplicates(["wmo", "nominal_time"], keep="last")
        miss = man[man.status == "not_in_inventory"].groupby("wmo").size().rename("n_synoptic_missing")
        bys = bys.merge(miss.reset_index(), on="wmo", how="left")
    num = bys.select_dtypes("number").columns.difference(["lat", "lon", "pct_pass"])
    bys[num] = bys[num].fillna(0).astype(int)
    bys = bys.sort_values("icao")
    bys.to_csv(proc / "counts_by_station.csv", index=False)

    byh = tally(m, ["hour_class"]).reset_index()
    byh.to_csv(proc / "counts_by_hour.csv", index=False)
    bynh = tally(m, ["nominal_hour"]).reset_index()
    bynh.to_csv(proc / "counts_by_nominal_hour.csv", index=False)
    bym = tally(m, ["month", "hour_class"]).reset_index()
    bym.to_csv(proc / "counts_by_month.csv", index=False)
    byp = tally(m, ["phase", "hour_class"]).reset_index()
    byp.to_csv(proc / "counts_by_phase.csv", index=False)
    fl = m.groupby("wmo")[FLAGS].sum().astype(int).reset_index().merge(st[["wmo", "icao"]], on="wmo", how="left")
    fl.to_csv(proc / "counts_flags_by_station.csv", index=False)
    qs = pd.read_csv(proc / "qc_summary.csv") if (proc / "qc_summary.csv").exists() else None

    # ------------------------------------------------------------------ map
    out_dir = project_path("outputs/obs")
    out_dir.mkdir(parents=True, exist_ok=True)
    make_map(bys, out_dir / "station_counts_map.png", m)

    # ------------------------------------------------------------------ markdown
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    L = [f"# Observed sounding counts (UWyo), generated {now}", "",
         f"Period covered by the parsed data: {m.nominal_time.min():%Y-%m-%d %HZ} to {m.nominal_time.max():%Y-%m-%d %HZ}. "
         f"Stations with data: {m.wmo.nunique()}. Soundings: **{len(m)}** before QC, **{int(m.qc_pass.sum())}** "
         f"pass all QC ({100 * m.qc_pass.mean():.1f}%). Data-quality-only pass: {int(m.qc_data_ok.sum())}; "
         f"environment-only pass (no deep saturation or ascent anomaly): {int(m.qc_env_ok.sum())}.", "",
         f"UWyo inventory: **{len(inv)}** launches listed in the period at {inv.wmo.nunique()} verified stations "
         f"(downloaded and parsed so far: {len(m)}, or {100 * len(m) / max(len(inv), 1):.0f}%). The tables of parsed "
         "soundings below cover only what has been downloaded. The inventory tables give the full pre-QC universe.", "",
         "Generated by scripts/obs/counts.py. CSV files are in data/processed/obs/counts_*.csv. "
         "Map: outputs/obs/station_counts_map.png.", "",
         "## UWyo inventory (all listed launches in the period, before download and QC)", "",
         "### By hour class and month", "", inv_m.to_markdown(index=False), "",
         "### By nominal hour", "", inv_h.to_markdown(index=False), "",
         "### By station", "", inv_st.to_markdown(index=False), "",
         "## Parsed soundings by launch hour (before and after QC)", "", byh.to_markdown(index=False), "",
         "### By nominal hour", "", bynh.to_markdown(index=False), "",
         "## By month", "", bym.to_markdown(index=False), "",
         "## By model phase (config model_phases)", "", byp.to_markdown(index=False), ""]
    if qs is not None:
        L += ["## QC flags", "", "n_flagged_only_this = soundings failed by this flag alone.", "",
              qs.to_markdown(index=False), ""]
    cols = ["icao", "wmo", "n_total", "n_qc_pass", "pct_pass", "n_total_00", "n_qc_pass_00", "n_total_12",
            "n_qc_pass_12", "n_total_special", "n_qc_pass_special"] + (
        ["n_synoptic_missing"] if "n_synoptic_missing" in bys else [])
    cols = [c for c in cols if c in bys]
    L += ["## By station", "", bys[cols].to_markdown(index=False), ""]
    project_path("logbook/obs_counts.md").write_text("\n".join(L))
    print("\n".join(L[:4]))


def make_map(bys, path, m):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    blues = LinearSegmentedColormap.from_list(
        "seq_blue", ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"])
    d = bys[bys.n_total > 0].copy()
    proj = ccrs.LambertConformal(central_longitude=-97.5, standard_parallels=(38.5, 38.5))
    fig = plt.figure(figsize=(13, 8.2), dpi=150)
    ax = fig.add_axes([0.02, 0.1, 0.96, 0.8], projection=proj)
    ax.set_extent([-122, -72, 23, 50], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.STATES.with_scale("50m"), edgecolor="#c8c8c8", linewidth=0.5)
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="#9a9a9a", linewidth=0.6)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), edgecolor="#9a9a9a", linewidth=0.6)
    smax = max(d.n_total.max(), 1)
    sc = ax.scatter(d.lon, d.lat, s=30 + 270 * d.n_qc_pass / smax, c=d.pct_pass, cmap=blues, vmin=0, vmax=100,
                    edgecolor="white", linewidth=1.5, transform=ccrs.PlateCarree(), zorder=3)
    for r in d.itertuples():
        ax.text(r.lon, r.lat - 0.75, f"{r.icao}\n{r.n_qc_pass}/{r.n_total}", fontsize=6.2, ha="center", va="top",
                color="#333333", transform=ccrs.PlateCarree(), zorder=4, linespacing=0.95)
    cax = fig.add_axes([0.3, 0.06, 0.4, 0.018])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_label("Share of soundings passing all QC (%)", fontsize=9, color="#333333")
    cb.outline.set_visible(False)
    t0, t1 = m.nominal_time.min(), m.nominal_time.max()
    fig.text(0.02, 0.95, f"UWyo RAOBs, {t0:%d %b} to {t1:%d %b %Y}: {int(m.qc_pass.sum())} of {len(m)} soundings "
             f"pass QC at {d.wmo.nunique()} stations", fontsize=13, color="#111111", weight="bold")
    fig.text(0.02, 0.92, "Label: passing / total soundings (all launch hours). Marker area scales with the number "
             "passing QC.", fontsize=9, color="#555555")
    fig.savefig(path, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
