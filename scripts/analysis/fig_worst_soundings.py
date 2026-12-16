"""The observed soundings with the largest forecast errors, per base variable: skew-T, hodograph, error profile (D-020).

Ranking (per variable: temperature, dew point, mixing ratio, wind speed), GRIB interp, QC-pass RAOBs without a
suspect surface pressure (D-414):
  1. for each sounding and lead: RMS of model − obs over the 100-m AGL levels 0-12 km (>= half the levels present);
  2. score = mean of that RMS over the GRIB leads (>= MIN_LEADS leads), so a sounding ranks high when the forecasts
     are wrong at every lead, not when one run went astray.
The top TOP soundings per variable are plotted with every GRIB lead valid at that time, coloured by lead.
Large scores can also come from observation problems that passed QC: read the figures with that in mind.

  work/worst_rank.parquet                     score, per-lead RMS and mean error for every ranked sounding
  tables/worst_soundings.csv                  the top TOP per variable (with the RAOB's deepest saturated layer over
                                              water and over ice, D-112, to help spot humidity-sensor problems)
  figures/worst/<var>/rankNN_<ICAO>_<YYYYmmddHH>.png
        left: skew-T (observed black; forecasts by lead; T solid, Td dashed), standard pressure levels
        top right: hodograph 0-12 km AGL (100-m grid); dots every 3 km on the observed trace
        bottom right: model − obs profile of the ranked variable, 0-12 km AGL, per lead
"""
from __future__ import annotations

import argparse
import glob

import numpy as np
import pandas as pd

from an_common import (GRIB_LEADS, TEXT2, VAR_LABEL, load_json, parse_args_common, paths, project_path, setup_mpl,
                       stamp)

plt = setup_mpl()
RANK_VARS = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
TOP = 20
TOP_M = 12000
MIN_LEADS = 4
MIN_LEV_FRAC = 0.5


def _src_filter(pc):
    return pc.field("source").isin(["grib", "grib3km"]) & (pc.field("point") == "interp") & pc.field("qc_pass")


def rank(pairs_dir) -> pd.DataFrame:
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    nlev_min = MIN_LEV_FRAC * (TOP_M / 100 + 1)
    parts = []
    for f in sorted(glob.glob(str(pairs_dir / "errors_agl" / "valid_date=*" / "part-0.parquet"))):
        t = pds.dataset(f).to_table(
            columns=["wmo", "icao", "nominal_time", "lead_h", "variable", "level", "error"],
            filter=_src_filter(pc) & pc.field("variable").isin(RANK_VARS) & (pc.field("level") >= 100)
                   & (pc.field("level") <= TOP_M))
        d = t.to_pandas()
        if d.empty:
            continue
        d["variable"] = d.variable.astype(str); d["icao"] = d.icao.astype(str)
        d["e2"] = d.error.astype("f8") ** 2
        g = d.groupby(["wmo", "icao", "nominal_time", "variable", "lead_h"]).agg(
            n=("error", "size"), ms=("e2", "mean"), me=("error", "mean")).reset_index()
        parts.append(g[g.n >= nlev_min])
    r = pd.concat(parts, ignore_index=True)
    r["rms"] = np.sqrt(r.ms)
    s = r.groupby(["wmo", "icao", "nominal_time", "variable"]).agg(
        score=("rms", "mean"), n_leads=("rms", "size"), mean_err=("me", "mean"), max_rms=("rms", "max")).reset_index()
    s = s[s.n_leads >= MIN_LEADS]
    per = r.pivot_table(index=["wmo", "nominal_time", "variable"], columns="lead_h", values="rms")
    per.columns = [f"rms_f{int(c):02d}" for c in per.columns]
    return s.merge(per.reset_index(), on=["wmo", "nominal_time", "variable"], how="left")


def lead_colors(leads):
    """Single-hue sequential ramp, light (short lead) to dark (long lead)."""
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("lead", ["#8fc1f5", "#2a7ad9", "#0b3a80", "#061d42"])
    L = sorted(leads)
    return {l: cm(i / max(len(L) - 1, 1)) for i, l in enumerate(L)}


def load_case(pairs_dir, obs_dir, wmo, t):
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    date = t.strftime("%Y-%m-%d")
    key = (pc.field("wmo") == int(wmo)) & (pc.field("nominal_time") == pd.Timestamp(t).to_pydatetime())
    fp = pairs_dir / "errors_plev" / f"valid_date={date}" / "part-0.parquet"
    fa = pairs_dir / "errors_agl" / f"valid_date={date}" / "part-0.parquet"
    cols = ["lead_h", "variable", "level", "model", "obs", "error"]
    pl = pds.dataset(fp).to_table(columns=cols, filter=key & _src_filter(pc)
                                  & pc.field("variable").isin(["temp_c", "dwpt_c"])).to_pandas()
    ag = pds.dataset(fa).to_table(columns=cols, filter=key & _src_filter(pc) & (pc.field("level") <= TOP_M)
                                  & pc.field("variable").isin(["u_ms", "v_ms"] + RANK_VARS)).to_pandas()
    for d in (pl, ag):
        d["variable"] = d.variable.astype(str)
    part = obs_dir / "soundings.parquet" / f"{t:%Y%m}_{int(wmo)}.parquet"
    ob = pd.read_parquet(part)
    ob = ob[pd.to_datetime(ob.nominal_time, utc=True) == t].sort_values("pres_hpa", ascending=False)
    return pl, ag, ob


def case_fig(row, k, pl, ag, ob, var, meta, od):
    from metpy.plots import Hodograph, SkewT
    from metpy.units import units
    leads = sorted(set(pl.lead_h) | set(ag.lead_h))
    col = lead_colors(GRIB_LEADS)
    fig = plt.figure(figsize=(12.5, 7.6))
    skew = SkewT(fig, rotation=45, rect=(0.06, 0.08, 0.44, 0.82))
    # observed: native resolution
    o = ob[np.isfinite(ob.pres_hpa) & (ob.pres_hpa >= 100)]
    ot = o[np.isfinite(o.temp_c)]; od_ = o[np.isfinite(o.dwpt_c)]
    skew.plot(ot.pres_hpa.to_numpy() * units.hPa, ot.temp_c.to_numpy() * units.degC, color="#191919", lw=2.2,
              label="RAOB", zorder=5)
    skew.plot(od_.pres_hpa.to_numpy() * units.hPa, od_.dwpt_c.to_numpy() * units.degC, color="#191919", lw=2.2,
              ls="--", zorder=5)
    for L in leads:
        for v, ls in (("temp_c", "-"), ("dwpt_c", "--")):
            x = pl[(pl.lead_h == L) & (pl.variable == v)].sort_values("level", ascending=False)
            if len(x):
                skew.plot(x.level.to_numpy() * units.hPa, x.model.to_numpy() * units.degC, color=col[L], lw=1.3,
                          ls=ls, label=f"{L} h" if v == "temp_c" else None)
    tmin = np.nanmin([od_.dwpt_c[od_.pres_hpa >= 300].min() if len(od_) else -40, -40])
    skew.ax.set_xlim(max(tmin, -50), 45)
    skew.ax.set_ylim(1050, 100)
    skew.plot_dry_adiabats(lw=0.5, alpha=0.25); skew.plot_moist_adiabats(lw=0.5, alpha=0.25)
    skew.plot_mixing_lines(lw=0.5, alpha=0.25)
    skew.ax.set_xlabel("Temperature (°C)"); skew.ax.set_ylabel("Pressure (hPa)")
    skew.ax.legend(loc="lower left", fontsize=7.5, title="T solid, Td dashed", title_fontsize=7.5, ncol=2)

    # hodograph 0-12 km AGL
    axh = fig.add_axes([0.58, 0.47, 0.38, 0.41])
    oo = o[np.isfinite(o.u_ms) & np.isfinite(o.v_ms) & (o.hght_agl_m <= TOP_M)]
    rng = np.nanmax(np.hypot(oo.u_ms, oo.v_ms)) if len(oo) else 20
    um = ag[ag.variable == "u_ms"]; vm = ag[ag.variable == "v_ms"]
    if len(um):
        rng = max(rng, np.nanmax(np.abs(np.r_[um.model, vm.model])))
    h = Hodograph(axh, component_range=float(np.ceil((rng + 3) / 10) * 10))
    h.add_grid(increment=10, lw=0.5, color="#cccccc")
    for L in leads:
        u = um[um.lead_h == L].sort_values("level"); v = vm[vm.lead_h == L].sort_values("level")
        m = u.merge(v, on="level", suffixes=("_u", "_v"))
        if len(m):
            axh.plot(m.model_u, m.model_v, color=col[L], lw=1.3)
    if len(oo):
        axh.plot(oo.u_ms, oo.v_ms, color="#191919", lw=2.2)
        for z in (0, 3000, 6000, 9000):
            i = np.argmin(np.abs(oo.hght_agl_m.to_numpy() - z))
            if abs(oo.hght_agl_m.iloc[i] - z) < 300:
                axh.plot(oo.u_ms.iloc[i], oo.v_ms.iloc[i], "o", color="#191919", ms=4)
                axh.annotate(f"{z // 1000}", (oo.u_ms.iloc[i], oo.v_ms.iloc[i]), xytext=(3, 3),
                             textcoords="offset points", fontsize=7)
    axh.set_xlabel("u (m/s)", fontsize=8); axh.set_ylabel("v (m/s)", fontsize=8); axh.tick_params(labelsize=7)
    axh.set_title("Hodograph 0–12 km AGL (dots: 0/3/6/9 km, RAOB)", fontsize=9)

    # error profile of the ranked variable
    axe = fig.add_axes([0.62, 0.08, 0.34, 0.29])
    for L in leads:
        x = ag[(ag.lead_h == L) & (ag.variable == var)].sort_values("level")
        if len(x):
            axe.plot(x.error, x.level / 1000, color=col[L], lw=1.3)
    axe.axvline(0, color="#888888", lw=0.8)
    axe.set_ylim(0, TOP_M / 1000)
    name, unit = VAR_LABEL[var]
    axe.set_xlabel(f"{name} error, model − obs ({unit})", fontsize=8); axe.set_ylabel("km AGL", fontsize=8)
    axe.tick_params(labelsize=7)

    rms = ", ".join(f"{int(c[5:])} h {row[c]:.1f}" for c in row.index if c.startswith("rms_f") and np.isfinite(row[c]))
    fig.text(0.01, 0.975, f"#{k} {name}: {row.icao} ({int(row.wmo)}) {row.nominal_time:%Y-%m-%d %HZ} — "
             f"GRIB interp vs RAOB", fontsize=12.5, fontweight="bold", va="bottom")
    fig.text(0.01, 0.952, f"Score = mean over leads of the 0–12 km RMS {name.lower()} error: {row.score:.2f} {unit} "
             f"(mean error {row.mean_err:+.2f}). Per lead: {rms}.", fontsize=8.5, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = od / f"rank{k:02d}_{row.icao}_{row.nominal_time:%Y%m%d%H}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    ap.add_argument("--top", type=int, default=TOP)
    ap.add_argument("--rerank", action="store_true", help="recompute work/worst_rank.parquet")
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    rp = P["work"] / "worst_rank.parquet"
    if a.rerank or not rp.exists() or rp.stat().st_mtime < (P["pairs"] / "pairs_index.parquet").stat().st_mtime:
        rank(P["pairs"]).to_parquet(rp, index=False)
    r = pd.read_parquet(rp)
    r["nominal_time"] = pd.to_datetime(r.nominal_time, utc=True)
    reg = pd.read_parquet(P["pairs"] / "regimes.parquet", columns=["wmo", "nominal_time", "obs_psfc_suspect", "regime"])
    reg["nominal_time"] = pd.to_datetime(reg.nominal_time, utc=True)
    r = r.merge(reg, on=["wmo", "nominal_time"], how="left")
    r = r[~r.obs_psfc_suspect.fillna(False).astype(bool)]
    om = pd.read_parquet(P["obs"] / "soundings_meta.parquet",
                         columns=["wmo", "nominal_time", "sat_max_depth_m", "sat_ice_max_depth_m"])
    om["wmo"] = om.wmo.astype(int); om["nominal_time"] = pd.to_datetime(om.nominal_time, utc=True)
    r = r.merge(om.drop_duplicates(["wmo", "nominal_time"]), on=["wmo", "nominal_time"], how="left")
    top = (r.sort_values("score", ascending=False).groupby("variable", sort=False).head(a.top)
           .assign(rank=lambda x: x.groupby("variable").score.rank(ascending=False, method="first").astype(int)))
    top = top.sort_values(["variable", "rank"])
    top.to_csv(P["tab"] / "worst_soundings.csv", index=False)
    n = 0
    for var in RANK_VARS:
        od = P["fig"] / "worst" / var
        od.mkdir(parents=True, exist_ok=True)
        for f in od.glob("rank*.png"):
            f.unlink()
        for row in top[top.variable == var].itertuples(index=False):
            row = pd.Series(row._asdict())
            pl, ag, ob = load_case(P["pairs"], P["obs"], row.wmo, row.nominal_time)
            case_fig(row, int(row["rank"]), pl, ag, ob, var, meta, od)
            n += 1
    print(f"[fig_worst_soundings] {len(r)} ranked sounding-variables, {n} figures")


if __name__ == "__main__":
    main()
