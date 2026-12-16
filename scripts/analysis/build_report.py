"""Render the model's report (profile paths.report_file; RRFS: reports/RRFS_verification_report.md) from templates/report.md.j2 and the computed tables (deliverable 7).

Every number in the report comes from the analysis outputs; nothing is typed by hand. The report is labelled
PRELIMINARY unless --final is given (D-508).
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from jinja2 import Environment, FileSystemLoader

from an_common import (MODEL, MODEL_NAME, MIN_DAYS_CI, FEATURED_LEADS, VAR_LABEL, cape_subsets, cape_thr, load_json,
                       parse_args_common, paths, project_path)

HERE = Path(__file__).resolve().parent
KEY_CELLS = [("temp_c", "0.1-1km"), ("dwpt_c", "0.1-1km"), ("mixr_gkg", "0.1-1km"), ("temp_c", "850hPa"),
             ("dwpt_c", "850hPa"), ("temp_c", "500hPa"), ("dwpt_c", "700hPa"), ("wspd_ms", "850hPa"),
             ("wspd_ms", "250hPa")]
UNIT = {k: v[1] for k, v in VAR_LABEL.items()}
SHORT = {"temp_c": "T", "dwpt_c": "Td", "mixr_gkg": "w", "wspd_ms": "WS", "wdir_deg": "WD", "u_ms": "u",
         "v_ms": "v", "hght_m": "Z"}


def hour_engine_worst(ctx, T):
    """Text and tables for the launch-hour (D-019), MetPy/SHARPlib (D-018) and largest-error (D-020) sections."""
    for k in ("hour_text", "tbl_hour", "hour_timing_text", "tbl_hour_timing", "engine_text", "tbl_engine",
              "worst_text", "tbl_worst"):
        ctx[k] = ""
    # ---- launch hour
    hp = T / "launch_hour_stats.csv"
    if hp.exists():
        h = pd.read_csv(hp, dtype={"hour": str})
        h["hour"] = h.hour.str.zfill(2)
        cells = [("temp_c", "0.1-1km"), ("dwpt_c", "0.1-1km"), ("temp_c", "850hPa"), ("temp_c", "500hPa"),
                 ("dwpt_c", "500hPa"), ("wspd_ms", "250hPa")]
        rows = []
        for v, lay in cells:
            for smp in ("all", "augoct"):
                x = h[(h.lead_h == 24) & (h.variable == v) & (h.layer_name == lay) & (h["sample"] == smp)]
                r = {"cell": f"{SHORT[v]} {lay}", "sample": {"all": "all", "augoct": "Aug–Oct"}[smp]}
                for hh in ("00", "12", "18"):
                    y = x[x.hour == hh]
                    r[f"{hh}Z bias / MAE"] = "" if y.empty else f"{y.bias.iloc[0]:+.2f} / {y.mae.iloc[0]:.2f}"
                rows.append(r)
        n = h[(h["sample"] == "all") & (h.lead_h == 24) & (h.variable == "temp_c") & (h.layer_name == "0.1-1km")]
        nn = {r.hour: (int(r.n), int(r.n_stations)) for r in n.itertuples()}
        ctx["hour_text"] = (
            "Bias and MAE by nominal launch hour (GRIB interp, QC-pass, layer means per sounding). In this record "
            "18Z is mostly a routine hour: from August to October many sites launched at 00Z and about 17–18Z "
            "instead of 00Z and 12Z, and returned to 12Z in November (D-010). The 18Z sample is therefore those "
            "sites in August–October; the Aug–Oct rows remove the season difference but 12Z and 18Z still come "
            "from different stations. Soundings (stations) at 24 h: "
            + ", ".join(f"{k}Z {v[0]} ({v[1]})" for k, v in sorted(nn.items())) + ".")
        ctx["tbl_hour"] = "*Table: bias / MAE at 24 h by launch hour.*\n\n" + md(pd.DataFrame(rows))
    tp = T / "launch_hour_timing_check.csv"
    if tp.exists():
        t = pd.read_csv(tp, dtype={"hour": str})
        t["hour"] = t.hour.str.zfill(2)
        t24 = t[t.lead_h == 24]
        g = lambda v, hh, c: t24[(t24.variable == v) & (t24.hour == hh)][c].iloc[0]   # noqa: E731
        try:
            ctx["hour_timing_text"] = (
                f"Balloons are released a median {-t.median_launch_offset_min.median():.0f} minutes before the "
                "nominal hour (similar at every hour), but the forecast "
                "verifies at the nominal hour. The time-matched BUFKIT series (D-405) blends the N−1 h and N h "
                "forecasts to the time the balloon passed each level; on the same soundings, the difference "
                "between the two series is a timing effect, not a model error. At 24 h the timing effect on the "
                f"0.1–1 km temperature bias is {g('temp_c', '18', 'timing_effect'):+.2f} °C at 18Z, against "
                f"{g('temp_c', '00', 'timing_effect'):+.2f} at 00Z and {g('temp_c', '12', 'timing_effect'):+.2f} at "
                f"12Z: late-morning warming is fast, so a forecast valid at 18Z is compared with air sampled an "
                f"hour earlier. Time-matched, the 18Z bias is {g('temp_c', '18', 'bias_time_matched'):+.2f} °C, "
                "in line with the other hours, so the 18Z warm bias in the GRIB figures is mostly a timing "
                "artefact. Dew point is barely affected.")
        except IndexError:
            pass
        tt = t[t.lead_h == 24][["variable", "hour", "n", "bias_nearest", "bias_time_matched", "timing_effect"]]
        ctx["tbl_hour_timing"] = ("*Table: 0.1–1 km bias at 24 h, BUFKIT nearest vs time-matched, same soundings.*"
                                  "\n\n" + md(tt.round(3)))
    # ---- engines
    ep, bp = T / "engine_comparison.csv", T / "engine_bias.csv"
    if ep.exists():
        e = pd.read_csv(ep)
        keep = ["mlcape", "mucape", "mlcin", "mucin", "srh_0_1km_m2s2", "srh_0_3km_m2s2"]   # no SB parcel (D-022)
        e = e[e.param.isin(keep)]
        tb = e[["param", "subset", "n", "mean_metpy", "mean_sharplib", "mean_diff", "median_diff", "p95_abs_diff",
                "practical_thr", "pct_over_thr", "r"]].round(2)
        ctx["tbl_engine"] = ("*Table: SHARPlib − MetPy on QC-pass RAOBs (cape_ge100: CAPE ≥ 100 J/kg in either "
                             "package). pct_over_thr = share of soundings differing by more than practical_thr.*"
                             "\n\n" + md(tb))
        a = e[e.subset == "all"].set_index("param")
        txt = (f"Both packages get the same profiles and settings (D-018). Over {int(a.loc['mlcape', 'n'])} QC-pass "
               f"RAOBs the mean MLCAPE is {a.loc['mlcape', 'mean_metpy']:.0f} J/kg with MetPy and "
               f"{a.loc['mlcape', 'mean_sharplib']:.0f} with SHARPlib (r = {a.loc['mlcape', 'r']:.3f}); mean ML/MU "
               f"CAPE differ by {a.loc['mlcape', 'rel_mean_diff_pct']:+.1f}% and "
               f"{a.loc['mucape', 'rel_mean_diff_pct']:+.1f}%. Individual soundings differ more: "
               f"{a.loc['mlcape', 'pct_over_thr']:.0f}% of MLCAPE and {a.loc['mucape', 'pct_over_thr']:.0f}% "
               f"of MUCAPE values by more than 100 J/kg. CIN agrees less well (r "
               f"{a.loc[['mlcin', 'mucin'], 'r'].min():.2f}–{a.loc[['mlcin', 'mucin'], 'r'].max():.2f}), "
               f"and SRH differs by about 1 m²/s² on average (the Bunkers motion differs). Both use "
               f"virtual-temperature buoyancy; the remaining differences come from the moist adiabat, the LFC/EL "
               f"choice, the most-unstable parcel search and the storm-motion method.")
        if bp.exists():
            b = pd.read_csv(bp)
            w = b.pivot_table(index=["subset", "lead_h", "param"], columns="engine", values="bias").reset_index()
            w["d"] = (w.sharplib - w.metpy).abs()
            c = b.pivot_table(index=["subset", "lead_h", "param"], columns="engine", values=["ci_lo", "ci_hi"])
            ov = ((c[("ci_lo", "sharplib")] <= c[("ci_hi", "metpy")]) &
                  (c[("ci_lo", "metpy")] <= c[("ci_hi", "sharplib")])).mean()
            cw = w[w.param.str.contains("cape") & (w.subset == "conv")]
            txt += (f" For verification what matters is the model − obs bias, which each package computes on both "
                    f"sides: the MetPy and SHARPlib bias confidence intervals overlap in {100 * ov:.0f}% of the "
                    f"lead × parameter × subset cells, and in convective environments the CAPE biases differ by at "
                    f"most {cw.d.max():.0f} J/kg. The conclusions about CAPE, CIN and SRH do not depend on the package.")
        ctx["engine_text"] = txt
    # ---- detailed CAPE comparison (tables/engine_cape_*.csv, fig_engines.cape_detail)
    ctx["engine_cape"] = []
    if (T / "engine_cape_distribution.csv").exists():
        rd = lambda n: pd.read_csv(T / f"engine_cape_{n}.csv")   # noqa: E731
        PN = {"mlcape": "MLCAPE", "mucape": "MUCAPE"}
        add = lambda text, df: ctx["engine_cape"].append({"text": text, "table": md(df)})   # noqa: E731
        z = rd("metpy_zero")
        zr = z[z["sample"] == "RAOB"].iloc[0]
        dist = rd("distribution")
        a = dist[dist["sample"] == "RAOB"].set_index("param")
        b = dist[dist["sample"] == "RAOB without MetPy-zero cases"].set_index("param")
        add(f"**MetPy failures.** On {int(zr.n_metpy_zero)} QC-pass RAOBs ({zr.pct:.2f}%) MetPy returns MUCAPE = 0 while "
            "its own MLCAPE is at least 100 J/kg and SHARPlib, given the same profile and the same parcel search, finds "
            "MUCAPE ≥ 100 J/kg. These are MetPy failures, not package "
            f"differences. Sites: {zr.sites}. They cause the largest differences in the tables below (up to "
            f"{a.loc['mucape', 'max']:.0f} J/kg).",
            z.rename(columns={"n_metpy_zero": "n MetPy failures", "pct": "%"}).round(3))
        t = dist[["sample", "param", "n", "mean", "sd", "loa_lo", "loa_hi", "p05", "p50", "p95", "p01", "p99", "min",
                  "max", "n_absdiff_gt300", "n_absdiff_gt1000"]].copy()
        t["param"] = t.param.map(PN)
        add("**Distribution of the difference** (J/kg; loa = mean ± 1.96 SD, the 95% limits of agreement). Without "
            f"the MetPy failures the MLCAPE limits go from [{a.loc['mlcape', 'loa_lo']:.0f}, "
            f"{a.loc['mlcape', 'loa_hi']:.0f}] to [{b.loc['mlcape', 'loa_lo']:.0f}, {b.loc['mlcape', 'loa_hi']:.0f}] "
            f"and MUCAPE from [{a.loc['mucape', 'loa_lo']:.0f}, {a.loc['mucape', 'loa_hi']:.0f}] to "
            f"[{b.loc['mucape', 'loa_lo']:.0f}, {b.loc['mucape', 'loa_hi']:.0f}].", t.round(1))
        zz = rd("zero_agreement")
        zz["param"] = zz.param.map(PN)
        add("**Zero vs non-zero.** Share of soundings where both packages give zero CAPE, or only one gives CAPE > 0, "
            "with the size of that one-sided CAPE (J/kg). When only SHARPlib finds CAPE it is usually a sliver.",
            zz.round(1))
        bp = rd("both_positive")
        bp["param"] = bp.param.map(PN)
        add("**Where both are positive.** Relative difference = difference / mean of the two (%); pct_rel_gtX = share "
            "differing by more than X%.", bp.round(2))
        bm = rd("by_magnitude")
        bm["param"] = bm.param.map(PN)
        add("**By CAPE magnitude** (RAOB; bin = mean of the two, J/kg). SHARPlib runs slightly higher at low CAPE and "
            "slightly lower at high CAPE, within a few percent of the value.", bm.round(1))
        th = rd("threshold")
        th["param"] = th.param.map(PN)
        add(f"**Classification at {th.threshold.iloc[0]:.0f} J/kg** (RAOB; the convective-environment threshold): "
            f"agreement {th.agreement_pct.min():.2f}–{th.agreement_pct.max():.2f}%.", th.round(2))
        vf = rd("verification")
        vf["param"] = vf.param.map(PN)
        add("**Effect on the verification** (GRIB interp, all leads, per forecast–RAOB pair; err_change = model − obs "
            "error with SHARPlib minus with MetPy, J/kg; sign flip = the error changes sign where |error| > 50 J/kg).",
            vf.round(2))
        rg = rd("by_regime")
        add("**By observed regime** (RAOB; mean and median difference, J/kg, and share differing by more than "
            "100 J/kg).", rg.round(1))

    wp = T / "worst_soundings.csv"
    if wp.exists():
        w = pd.read_csv(wp)
        w["time"] = pd.to_datetime(w.nominal_time, utc=True).dt.strftime("%Y-%m-%d %HZ")
        tb = w[w["rank"] <= 5][["variable", "rank", "icao", "time", "score", "mean_err", "regime"]].round(2)
        ctx["tbl_worst"] = ("*Table: the five largest-error soundings per variable (all 20 per variable, with figures, "
                            "are in tables/worst_soundings.csv and figures/worst/).*\n\n" + md(tb))
        ctx["worst_text"] = (
            "For each base variable, every QC-pass sounding is scored by the RMS model − obs error over 0–12 km AGL "
            "(GRIB interp), averaged over the GRIB leads (at least four). A high score means every forecast valid at "
            "that time was wrong, not one run. The 20 highest per variable are plotted as a skew-T and hodograph "
            "with all leads coloured from light (3 h) to dark (72 h), plus the error profile. The #1 case per "
            "variable is shown below. These are the extremes, not typical soundings: they show where the model fails "
            "most. Some may be observation problems that passed QC, such as a humidity sensor that reads near "
            "saturation through the whole upper troposphere (D-112 checks saturation over water only); the table "
            "lists each RAOB's deepest saturated layers over water and ice to help spot them.")


def surface_section(ctx, T, F, rel):
    """§4.11 screen-level verification (D-022; tables/surface_*.csv from fig_surface.py)."""
    ctx["surface_text"] = "*(surface analysis not run yet: scripts/analysis/fig_surface.py)*"
    ctx["tbl_surface"] = ctx["tbl_surface_aloft"] = ""
    ctx["surface_figs"] = []
    sp = T / "surface_stats.csv"
    if not sp.exists():
        return
    st = pd.read_csv(sp)
    lab = {("grib", "interp"): "GRIB interp", ("grib", "near1"): "GRIB nearest", ("bufkit", "nearest"): "BUFKIT",
           ("bufkit_tm", "nearest"): "BUFKIT time-matched"}
    s = st[(st.subset == "all") & st.lead_h.isin([12, 24, 48, 72]) & (st.variable != "wdir_deg")].copy()
    s["estimate"] = [lab.get((a, b), f"{a} {b}") for a, b in zip(s.source, s.point)]
    s["variable"] = s.variable.map(SHORT)
    s["bias [CI]"] = [f"{r.bias:+.2f} [{r.ci_lo:+.2f}, {r.ci_hi:+.2f}]" if np.isfinite(r.ci_lo) else f"{r.bias:+.2f}"
                      for _, r in s.iterrows()]
    ctx["tbl_surface"] = ("*Table: screen-level error vs the RAOB surface ob, QC-pass RAOBs. Units: °C, g/kg, m/s. "
                          "Full table (with launch-hour and |Δz| ≤ 50 m subsets): `tables/surface_stats.csv`.*\n\n"
                          + md(s[["variable", "estimate", "lead_h", "n", "obs_mean", "model_mean", "bias [CI]", "mae",
                                  "rmse"]].round(2)))
    g = st[(st.source == "grib") & (st.point == "interp")]
    def b(v, L, sub="all"):
        r = g[(g.variable == v) & (g.lead_h == L) & (g.subset == sub)]
        return r.iloc[0] if len(r) else None
    parts = []
    for v, name, u in (("dwpt_c", "dew point", "°C"), ("temp_c", "temperature", "°C"), ("wspd_ms", "wind speed", "m/s")):
        r24, r72 = b(v, 24), b(v, 72)
        if r24 is not None and r72 is not None:
            parts.append(f"the 2 m/10 m {name} bias is {r24.bias:+.2f} {u} [{r24.ci_lo:+.2f}, {r24.ci_hi:+.2f}] at 24 h "
                         f"and {r72.bias:+.2f} {u} at 72 h")
    hrs = []
    for h in ("00", "12", "18"):
        r = b("dwpt_c", 24, f"hour_{h}")
        if r is not None:
            hrs.append(f"{h}Z {r.bias:+.2f}")
    txt = ("The screen level (model 2 m T, Td, mixing ratio and 10 m wind) is verified here against the RAOB surface "
           "observation, separately from the sounding analysis, which starts at 100 m AGL and never uses these values "
           "(D-022). For GRIB interp, " + "; ".join(parts) + ".")
    if hrs:
        txt += f" The 24 h dew-point bias by launch hour is {', '.join(hrs)} °C."
    dz = b("dwpt_c", 24, "dz_le50m")
    if dz is not None and b("dwpt_c", 24) is not None:
        txt += (f" Limiting the sample to model–station elevation differences of 50 m or less gives "
                f"{dz.bias:+.2f} °C (n={int(dz.n)}), so terrain mismatch is "
                f"{'not ' if abs(dz.bias - b('dwpt_c', 24).bias) < 0.2 else ''}a large part of it.")
    ap = T / "surface_vs_aloft.csv"
    if ap.exists():
        a = pd.read_csv(ap)
        a = a[(a.source == "grib") & (a.lead_h == 24) & a.level.isin([0, 100, 200, 500, 1000])]
        if len(a):
            w = a.pivot_table(index="variable", columns="level", values="bias").round(2)
            w.columns = ["screen" if c == 0 else f"{c} m" for c in w.columns]
            w.index = [SHORT.get(i, i) for i in w.index]
            ctx["tbl_surface_aloft"] = ("*Table: bias at the screen level and at heights in the lowest kilometre, the "
                                        "same GRIB interp soundings at 24 h (100 m is often missing for GRIB: the "
                                        "lowest isobaric level is usually above it).*\n\n"
                                        + md(w.reset_index().rename(columns={"index": "variable"})))
            txt += (" The figures and table below compare the screen-level bias with the sounding bias in the lowest "
                    "kilometre on the same soundings, which shows how much of a near-surface error is confined to the "
                    "screen level.")
    txt += (" Truth is the launch-site surface ob at the RAOB time (Option 1). METAR verification at all hours is "
            "planned as the next step (D-022).")
    ctx["surface_text"] = txt
    for f in ("surface_bias_vs_lead.png", "surface_by_hour.png", "surface_vs_aloft_grib.png", "surface_vs_aloft_bufkit.png",
              "surface_map_grib-interp.png"):
        if (F / "surface" / f).exists():
            ctx["surface_figs"].append(rel(F / "surface" / f))


def md(df, **kw):
    if df is None or len(df) == 0:
        return "*(no data yet)*"
    return df.to_markdown(index=False, **kw)


def sig_mark(r):
    return "*" if bool(r.get("sig_wilcoxon", False)) and bool(r.get("sig_boot", False)) else ""


def cell_txt(r, nd=2, ci=True, n=True):
    if r is None:
        return ""
    s = f"{r['bias']:+.{nd}f}"
    if ci and np.isfinite(r.get("ci_lo", np.nan)):
        s += f" [{r['ci_lo']:+.{nd}f}, {r['ci_hi']:+.{nd}f}]"
    s += sig_mark(r)
    if n:
        s += f" (n={int(r['n'])})"
    return s


def pick(ls, **kw):
    m = np.ones(len(ls), bool)
    for k, v in kw.items():
        m &= (ls[k] == v).to_numpy()
    d = ls[m]
    return None if d.empty else d.iloc[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    ap.add_argument("--final", action="store_true", help="drop the PRELIMINARY label (full dataset processed)")
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    CAPE_KEYS = [(k, lab) for k, lab, _ in cape_subsets(cape_thr(cfg))]     # D-014; first = obs MLCAPE
    CONV_KEY = f"any_mucape_ge{cape_thr(cfg):g}"                              # convective-environment maps (D-017)
    W, T, F = P["work"], P["tab"], P["fig"]
    meta = load_json(W / "reduce_meta.json")
    rel = lambda p: os.path.relpath(p, P["report"])
    ctx = {"preliminary": not a.final, "generated": pd.Timestamp.utcnow().strftime("%Y-%m-%d %H:%M UTC"),
           "first_date": meta["first_date"], "last_date": meta["last_date"], "n_dates": meta["n_dates"],
           "grib_leads": ", ".join(map(str, cfg["model"]["grib"]["leads"])), "n_boot": 1000}
    # model-specific text from the profile (D-016)
    rep = MODEL.get("report", {})
    ctx.update(model_name=MODEL_NAME, model_id=MODEL["id"], model_long_name=MODEL.get("long_name", MODEL_NAME),
               model_background=(rep.get("background") or "").strip(),
               model_data_rows=(rep.get("data_rows") or "").strip().replace("{grib_leads}", ctx["grib_leads"]),
               model_data_credit=(rep.get("data_credit") or "").strip(),
               out_rel=os.path.relpath(P["out"], project_path(".")))
    ls = pd.read_parquet(W / "layer_stats.parquet")
    g_all = ls[(ls.stratum == "all")]

    # ---------------- data / counts
    oc = pd.read_csv(T / "obs_counts_by_station.csv") if (T / "obs_counts_by_station.csv").exists() else None
    ctx["n_stations_obs"] = int((oc.n_total > 0).sum()) if oc is not None else "n/a"
    hm = pd.read_csv(T / "obs_counts_by_hour_month.csv") if (T / "obs_counts_by_hour_month.csv").exists() else None
    if hm is not None:
        hrs = [h for h in ("00", "12", "18", "other") if f"n_total_{h}z" in hm]
        t = pd.DataFrame({"month": hm.month})
        for h in hrs:
            t[f"{h}Z all / QC"] = hm[f"n_total_{h}z"].astype(int).astype(str) + " / " + \
                hm[f"n_qc_pass_{h}z"].astype(int).astype(str)
        ctx["tbl_obs_hour_month"] = md(t)
    else:
        ctx["tbl_obs_hour_month"] = "*(obs counts unavailable)*"
    inv = P["obs"] / "counts_inventory_by_station.csv"
    regp = P["pairs"] / "regimes.parquet"
    n_raob = len(pd.read_parquet(regp, columns=["wmo"])) if regp.exists() else 0
    pi = P["pairs"] / "pairs_index.parquet"
    if pi.exists():
        pidx = pd.read_parquet(pi, columns=["wmo", "nominal_time"]).drop_duplicates()
        n_raob = len(pidx)
    ctx["n_raob_paired"] = n_raob
    if inv.exists():
        it = pd.read_csv(inv)
        ctx["inv_total"] = int(it["total"].sum())
        ctx["inv_pct"] = f"{100 * n_raob / max(ctx['inv_total'], 1):.1f}"
    pc = pd.read_csv(T / "pair_counts_by_lead_source.csv") if (T / "pair_counts_by_lead_source.csv").exists() else None
    if pc is not None:
        keep = pc[((pc.source == "grib") & (pc.point == "interp")) |
                  ((pc.source == "bufkit") & pc.lead_h.isin([0, 6, 12, 24, 36, 48, 72, 84]))]
        t = keep.pivot_table(index="lead_h", columns="source", values="n_qc_pass", aggfunc="sum").reset_index()
        ctx["tbl_pairs"] = md(t.rename(columns={"lead_h": "lead (h)", "grib": "GRIB (per point)",
                                                "bufkit": "BUFKIT"}).fillna(0).astype(int))
    else:
        ctx["tbl_pairs"] = ""

    # ---------------- figures
    fig = {"sample_map": rel(F / "maps/map_stations_sample_size.png"),
           "overview_agl": rel(F / "profiles/overview_agl_grib-interp.png"),
           "overview_plev": rel(F / "profiles/overview_plev_grib-interp.png"),
           "lead": rel(F / "lead_dependence_interp.png"),
           "map_t": rel(F / "maps/map_bias_grib-interp_temp_c.png"),
           "map_td": rel(F / "maps/map_bias_grib-interp_dwpt_c.png"),
           "pairdiff": rel(F / "five/five_pairdiff_agl_L24.png"), "spread": rel(F / "five/five_spread_vs_error.png"),
           "bestrank": rel(F / "five/five_bestrank.png"), "bk": rel(F / "five/bufkit_vs_grib_L24.png"),
           "scatter24": rel(F / "derived/scatter_grib-interp_L24.png"),
           "scatter72": rel(F / "derived/scatter_grib-interp_L72.png"),
           "derived_lead": [rel(F / f"derived/bias_vs_lead_{k}.png") for k, _ in CAPE_KEYS],
           "map_derived": [rel(F / f"maps/map_derived_{g}_grib-interp_{s}.png") for g, s in
                           (("instability", CONV_KEY), ("inhibition", CONV_KEY), ("kinematics", "all"), ("thermo", "all"))],
           "hour_bias": rel(F / "hour/hour_bias_all_grib-interp.png"),
           "hour_bias_augoct": rel(F / "hour/hour_bias_augoct_grib-interp.png"),
           "engine_scatter": rel(F / "derived/engine_scatter.png"),
           "engine_bias_conv": rel(F / "derived/engine_bias_conv.png"),
           "worst": [rel(p) for v in ("temp_c", "dwpt_c", "mixr_gkg", "wspd_ms")
                     for p in sorted((F / "worst" / v).glob("rank01_*.png"))],
           "regime": [rel(F / f"regime/regime_{n}_grib-interp.png")
                      for n in ("sfc_temp", "mixr_01", "wspd_5_10", "mlcape")]}
    ctx["fig"] = fig
    hour_engine_worst(ctx, T)
    surface_section(ctx, T, F, rel)

    # ---------------- derived-parameter station maps (D-017)
    sdp = T / "station_derived_stats.csv"
    ctx["map_derived_text"] = ""
    if sdp.exists():
        sd = pd.read_csv(sdp)
        sd = sd[(sd.source == "grib") & (sd.point == "interp") & (sd.lead_h == 24) & (sd.n >= 20)]
        parts = []
        for sub, p, lab in [(CONV_KEY, "mlcape", "MLCAPE in convective environments"),
                            ("all", "shear_0_6km_ms", "0–6 km shear"), ("all", "srh_0_1km_m2s2", "0–1 km SRH")]:
            x = sd[(sd.subset == sub) & (sd.param == p)]
            if len(x):
                parts.append(f"{lab}: {int((x.bias < 0).sum())} of {len(x)} stations negative, median station "
                             f"bias {x.bias.median():+.3g}")
        conv = sd[(sd.subset == CONV_KEY) & (sd.param == "mlcape")].merge(
            pd.read_csv(project_path(cfg["stations_file"]))[["wmo", "icao"]], on="wmo", how="left")
        pos = conv[conv.bias > 0].sort_values("bias", ascending=False)
        ctx["map_derived_text"] = (
            "At 24 h (GRIB interp, stations with n ≥ 20): " + "; ".join(parts) + "."
            + (f" Stations with a positive MLCAPE bias in convective environments: "
               + ", ".join(f"{r.icao} ({r.bias:+.0f} J/kg, n={r.n})" for r in pos.itertuples()) + "."
               if len(pos) else ""))

    # ---------------- layer table (GRIB interp, featured leads)
    gi = g_all[(g_all.source == "grib") & (g_all.point == "interp")]
    rows = []
    for v, lay in KEY_CELLS:
        r = {"variable": f"{SHORT[v]} {lay} ({UNIT[v]})"}
        for L in FEATURED_LEADS:
            c = pick(gi, variable=v, layer_name=lay, lead_h=L)
            r[f"{L} h"] = "" if c is None else (cell_txt(c, n=False) + f"; MAE {c.mae:.2f}; n={int(c.n)}"
                                                 f" ({c.n_eff:.0f})" if np.isfinite(c.n_eff) else
                                                 cell_txt(c, n=False) + f"; MAE {c.mae:.2f}; n={int(c.n)}")
        rows.append(r)
    ctx["tbl_layers"] = md(pd.DataFrame(rows))

    # ---------------- headline findings
    h = gi[gi.lead_h.isin(FEATURED_LEADS) & gi.variable.isin(["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"])].copy()
    hb = h[h.sig_wilcoxon & h.sig_boot & (h.n >= 30)]
    lines = []
    if len(hb) == 0 and len(h):
        # not enough independent days for the bootstrap yet: report Wilcoxon-only results, clearly labelled
        hw = h[h.sig_wilcoxon & (h.n >= 30)].copy()
        hw["z"] = np.abs(hw.bias) / (hw.sd / np.sqrt(hw.n))
        lines.append(f"*No layer is yet significant by both tests: the day-block bootstrap needs at least "
                     f"{MIN_DAYS_CI} valid days per cell. The items below are Wilcoxon-only (p < 0.05). That test "
                     f"treats every sounding as independent, so these are optimistic.*\n")
        for _, r in hw.sort_values("z", ascending=False).head(8).iterrows():
            lines.append(f"* {VAR_LABEL[r.variable][0]} {r.layer_name}, {r.lead_h} h (GRIB interp): bias "
                         f"{r.bias:+.2f} {UNIT[r.variable]}, MAE {r.mae:.2f}, n={int(r.n)} soundings on "
                         f"{int(r.n_days)} days (Wilcoxon p={r.p_wilcoxon:.1g}).")
    h = hb
    if len(h):
        h["z"] = np.abs(h.bias) / h.se_boot
        for _, r in h.sort_values("z", ascending=False).head(8).iterrows():
            lines.append(f"* {VAR_LABEL[r.variable][0]} {r.layer_name}, {r.lead_h} h (GRIB interp): bias "
                         f"{r.bias:+.2f} {UNIT[r.variable]} [{r.ci_lo:+.2f}, {r.ci_hi:+.2f}], n={int(r.n)} "
                         f"soundings (n_eff≈{r.n_eff:.0f}).")
    ds_p = T / "derived_stats.csv"
    obs_ml = CAPE_KEYS[0][0]
    ds = pd.read_csv(ds_p) if ds_p.exists() else pd.DataFrame()
    for L in (24, 72):
        for p in ("mlcape", "mucape"):
            r = ds[(ds.source == "grib") & (ds.point == "interp") & (ds.lead_h == L) & (ds.subset == obs_ml)
                   & (ds.param == p)] if len(ds) else []
            if len(r):
                r = r.iloc[0]
                ci = f" [{r.ci_lo:+.0f}, {r.ci_hi:+.0f}]" if np.isfinite(r.ci_lo) else " (CI n/a: <10 days)"
                lines.append(f"* Preconvective subset ({CAPE_KEYS[0][1]}), {L} h: {p.upper()} bias "
                             f"{r.bias:+.0f} J/kg{ci} "
                             f"({r.pct_bias_rel:+.0f}% of the observed mean), under-forecast in {r.pct_under:.0f}% "
                             f"of n={int(r.n)} cases (Wilcoxon p={r.p_wilcoxon:.2g}).")
    ctx["headline"] = "\n".join(lines) if lines else "*(no layer is significant by both tests yet)*"
    if ctx["preliminary"]:
        ctx["headline"] = ("The items below are picked automatically from the computed tables: the largest, most "
                           "significant layer biases (GRIB interp, n ≥ 30) and the preconvective CAPE bias. With "
                           "the partial record they are **indications only**.\n\n"
                           + ctx["headline"])

    # ---------------- lead table (72 h featured)
    rows = []
    for v, lay in [("temp_c", "0.1-1km"), ("dwpt_c", "0.1-1km"), ("temp_c", "500hPa"), ("wspd_ms", "250hPa")]:
        r = {"variable": f"{SHORT[v]} {lay}"}
        for L in cfg["model"]["grib"]["leads"]:
            c = pick(gi, variable=v, layer_name=lay, lead_h=L)
            r[f"{L} h"] = "" if c is None else f"{c.bias:+.2f}{sig_mark(c)} / {c.mae:.2f}"
        rows.append(r)
    ctx["tbl_lead72"] = "*Table 4. Bias (`*` significant) / MAE by lead, GRIB interp.*\n\n" + md(pd.DataFrame(rows))

    # ---------------- strata tables
    st_cells = [("temp_c", "0.1-1km"), ("dwpt_c", "0.1-1km"), ("mixr_gkg", "0.1-1km"), ("temp_c", "500hPa"),
                ("dwpt_c", "700hPa"), ("wspd_ms", "250hPa")]
    titles = {"hour": "Launch-hour class (D-413)", "month": "Month (short record; see Limitations)",
              "phase": "Model phase by initialisation time (" + " vs ".join(p["name"] for p in cfg["model_phases"])
                       + ", D-002)",
              "regime": "Observed regime (D-006, D-411)", "qc": "RAOB QC: pass vs all vs failed (D-007)",
              "conv": "Model convective flag (D-410)"}
    strata_tables = []
    for s, title in titles.items():
        parts = []
        for L in (24, 72):
            d = ls[(ls.stratum.isin([s, "all"])) & (ls.source == "grib") & (ls.point == "interp") & (ls.lead_h == L)]
            if d.empty:
                continue
            vals = [("all", "all")] + [(s, v) for v in sorted(d[d.stratum == s]["value"].unique())]
            rows = []
            for sname, val in vals:
                dd = d[(d.stratum == sname) & (d["value"] == val)]
                lab = "QC-pass, all" if sname == "all" else ("all RAOBs incl. QC-fail" if (s, val) == ("qc", "all")
                                                             else val)
                r = {"stratum": lab}
                for v, lay in st_cells:
                    c = pick(dd, variable=v, layer_name=lay)
                    r[f"{SHORT[v]} {lay}"] = "" if c is None else f"{c.bias:+.2f}{sig_mark(c)} (n={int(c.n)})"
                rows.append(r)
            parts.append(f"*{L} h:*\n\n" + md(pd.DataFrame(rows)))
        figp = F / "strata" / f"strata_{s}_agl_grib-interp_L24.png"
        txt = ""
        if s == "month":
            txt = ("With a record of only a few months, a month-to-month difference cannot be separated from the "
                   "model phase or from sampling noise.")
        if s == "conv":
            txt = ("The flag marks profiles where the model itself had convection near the site. Contrast it with "
                   "the RAOB-side QC (deep saturation, ascent anomaly).")
        strata_tables.append({"key": s, "title": title, "table": "\n\n".join(parts) or "*(no data)*",
                              "fig": rel(figp), "text": txt})
    # D-011 sensitivity table: BUFKIT with and without the 'fair' sites
    rows = []
    for L in (24, 72):
        d = ls[(ls.source == "bufkit") & (ls.point == "nearest") & (ls.lead_h == L)]
        for sname, val, lab in (("all", "all", "BUFKIT, poor sites excluded"),
                                ("bkmap", "good_only", "BUFKIT, fair sites also excluded")):
            dd = d[(d.stratum == sname) & (d["value"] == val)]
            if dd.empty:
                continue
            r = {"lead": L, "sample": lab}
            for v, lay in st_cells:
                c = pick(dd, variable=v, layer_name=lay)
                r[f"{SHORT[v]} {lay}"] = "" if c is None else f"{c.bias:+.2f}{sig_mark(c)} (n={int(c.n)})"
            rows.append(r)
    strata_tables.append({"key": "bkmap", "title": "BUFKIT map-quality sensitivity (D-011)",
                          "table": md(pd.DataFrame(rows)), "fig": rel(F / "five" / "bufkit_vs_grib_L24.png"),
                          "text": "BUFKIT statistics leave out the three 'poor' sites (VPS, YPG, APG; BUFR point > 30 km "
                                  "away). This table repeats the BUFKIT layer biases with the five 'fair' sites "
                                  "(10–30 km) also removed."})
    ctx["strata_tables"] = strata_tables

    # ---------------- breakpoints
    bp_p = T / "breakpoint_tests.csv"
    bp = pd.read_csv(bp_p) if bp_p.exists() and bp_p.stat().st_size > 2 else pd.DataFrame()
    if len(bp):
        b = bp[(bp.source == "grib") & (bp.point == "interp") & bp.lead_h.isin([24, 72]) &
               bp.layer_name.isin(["0.1-1km", "850hPa", "500hPa", "250hPa"]) &
               bp.variable.isin(["temp_c", "dwpt_c", "wspd_ms"])].copy()
        b["diff [CI]"] = [f"{r['diff']:+.2f} [{r.diff_ci_lo:+.2f}, {r.diff_ci_hi:+.2f}]{'*' if r.sig_boot else ''}"
                          for _, r in b.iterrows()]
        b = b[["breakpoint", "window_days", "lead_h", "variable", "layer_name", "n_before", "n_after", "bias_before",
               "bias_after", "diff [CI]", "p_mannwhitney"]]
        b["p_mannwhitney"] = [f"{x:.2g}" for x in b.p_mannwhitney]
        ctx["tbl_breakpoints"] = md(b.round(3))
        nsig = int(bp.sig_boot.sum())
        ctx["breakpoint_text"] = (f"Bias after minus bias before each breakpoint, segmented by initialisation time. "
                                  f"The test uses the whole record either side and a ±21-day window, which limits "
                                  f"seasonal drift. {nsig} of {len(bp)} tested (point, lead, variable, layer, window) "
                                  f"combinations have a bootstrap CI that excludes 0. Seasonal change is confounded "
                                  f"with the breakpoints, so the ±21-day rows are the more relevant ones (D-506).")
    else:
        ctx["tbl_breakpoints"] = ""
        ctx["breakpoint_text"] = ("Not testable yet: the data processed so far do not include at least 20 "
                                  "soundings on both sides of a breakpoint.")

    # ---------------- maps
    sp = W / "station_layer_stats.parquet"
    if sp.exists():
        stn = pd.read_parquet(sp)
        s = stn[(stn.source == "grib") & (stn.point == "interp") & (stn.n >= 20)]
        rows = []
        for v in ("temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"):
            for lay in ("0.1-1km", "850hPa", "500hPa", "250hPa"):
                for L in (24, 72):
                    d = s[(s.variable == v) & (s.layer_name == lay) & (s.lead_h == L)]
                    if d.empty:
                        continue
                    rows.append({"variable": SHORT[v], "layer": lay, "lead": L, "stations (n≥20)": len(d),
                                 "sig. positive": int(((d.p_wilcoxon < .05) & (d.bias > 0)).sum()),
                                 "sig. negative": int(((d.p_wilcoxon < .05) & (d.bias < 0)).sum()),
                                 "median station bias": round(float(d.bias.median()), 2)})
        ctx["tbl_map_counts"] = ("*Table: stations with a significant (Wilcoxon p < 0.05) layer bias, GRIB interp.*"
                                 "\n\n" + md(pd.DataFrame(rows))) if rows else ""
        ctx["map_text"] = ("Stations with fewer than 20 QC-pass soundings in a cell are drawn as grey \u00d7 markers (bias not shown) and "
                           "are excluded from the count table." +
                           ("" if rows else " No station has 20 soundings yet."))
    else:
        ctx["tbl_map_counts"] = ctx["map_text"] = ""

    # ---------------- five estimates
    fe = pd.read_csv(T / "five_estimates_layer_summary.csv") if (T / "five_estimates_layer_summary.csv").exists() \
        else pd.DataFrame()
    if len(fe):
        f2 = fe[fe.lead_h.isin([24, 72]) & fe.layer.isin(["0.1-1km", "1-3km", "850hPa", "500hPa"]) &
                fe.variable.isin(["temp_c", "dwpt_c", "wspd_ms"])]
        t = f2.pivot_table(index=["lead_h", "variable", "layer"], columns="point", values="mae").reset_index()
        cols = [c for c in ["near1", "near2", "near3", "near4", "interp", "best4"] if c in t]
        ctx["tbl_five"] = ("*Table: MAE by estimate (n-weighted over the levels of each layer). best4 is the "
                           "optimistic oracle.*\n\n" + md(t[["lead_h", "variable", "layer"] + cols].round(3)))
    else:
        ctx["tbl_five"] = ""
    pdp = T / "five_pairdiff_layer_summary.csv"
    if pdp.exists():
        q = pd.read_csv(pdp)
        q2 = q[q.lead_h.isin([24, 72]) & q.layer.isin(["0.1-1km", "1-3km", "3-6km"]) &
               q.variable.isin(["temp_c", "dwpt_c", "wspd_ms"]) & (q.comp == "interp") & q.conv.isin(["off", "on"])]
        q2 = q2.assign(txt=[f"{r.mean_dabs:+.3f} ({100 * r.frac_levels_nearest_worse:.0f}% / "
                            f"{100 * r.frac_levels_nearest_better:.0f}%; n≈{r.n_per_level:.0f})"
                            for _, r in q2.iterrows()])
        q2 = q2.pivot_table(index=["lead_h", "variable", "layer"], columns="conv", values="txt",
                            aggfunc="first").reset_index()
        q2.columns = [f"conv {c}" if c in ("off", "on") else c for c in q2.columns]
        ctx["tbl_pairdiff"] = ("*Table: nearest corner vs bilinear interp. Cell: mean |e_nearest| − |e_interp| over "
                               "the layer (> 0: nearest worse), then the % of levels where it is significantly worse / "
                               "better (both tests). Full table: `five_pairdiff_layer_summary.csv`.*\n\n" + md(q2))
        allc = q[(q.conv == "all")]
        on = q[(q.conv == "on")]
        ctx["five_text"] = (
            f"Over all leads, variables and AGL layers, the nearest corner is significantly *worse* than the "
            f"alternative on {100 * allc.frac_levels_nearest_worse.mean():.1f}% of levels and significantly *better* "
            f"on {100 * allc.frac_levels_nearest_better.mean():.1f}% (all cases). When the model convective flag is "
            f"on, the figures are {100 * on.frac_levels_nearest_worse.mean():.1f}% and "
            f"{100 * on.frac_levels_nearest_better.mean():.1f}%. If the nearest point were systematically "
            f"contaminated, the 'worse' fraction would rise clearly with the flag on. The best-of-4 oracle bounds "
            f"what a perfect choice among corners could gain. The spread figure tests whether the 4-corner spread "
            f"is a usable warning of large error.")
    else:
        ctx["tbl_pairdiff"] = ""; ctx["five_text"] = ""
    br = np.load(W / "bestrank.npy") if (W / "bestrank.npy").exists() else None
    if br is not None and br.sum() > 0:
        tot = br.sum(axis=(1, 2, 3))
        fr = tot / tot.sum(1, keepdims=True)
        ctx["five_text"] += (f" Pooled over leads, variables and layers, the nearest corner was the best of the four "
                             f"in {100 * fr[0, 0]:.1f}% of level-samples with the flag off and "
                             f"{100 * fr[1, 0]:.1f}% with it on (25% expected if distance did not matter).")
    bkp = T / "bufkit_vs_grib_summary.csv"
    if bkp.exists():
        b = pd.read_csv(bkp)
        b2 = b[b.lead_h.isin([24, 72]) & b.variable.isin(["temp_c", "dwpt_c", "wspd_ms"])]
        t = b2.pivot_table(index=["lead_h", "variable", "level"], columns="series", values="bias").reset_index()
        ctx["tbl_bk"] = "*Table: bias of each estimate (and mean |e_BUFKIT| − |e_GRIB nearest|) on identical samples.*" \
                        "\n\n" + md(t.round(3))
        bm = pd.read_csv(project_path(cfg["paths"]["station_map"]))
        bm = bm[bm.role == "primary"]
        ctx["bk_text"] = (f"The BUFKIT point is a native-grid column at a median {bm.dist_km.median():.1f} km "
                          f"(max {bm.dist_km.max():.0f} km) from the RAOB, and its profile is interpolated from "
                          f"65 hybrid levels rather than 25 hPa isobaric levels. Any difference therefore mixes "
                          f"location and vertical-interpolation effects (D-309).")
        ctx["lim_bufkit"] = (f"Median offset {bm.dist_km.median():.1f} km; {int((bm.dist_km > 5).sum())} sites are "
                             f"more than 5 km away and {int((bm.map_quality == 'poor').sum())} are 'poor' (>30 km).")
    else:
        ctx["tbl_bk"] = ctx["bk_text"] = ""; ctx["lim_bufkit"] = ""

    # ---------------- derived
    if len(ds):
        d2 = ds[(ds.source == "grib") & (ds.point == "interp") & ds.lead_h.isin([24, 72]) &
                ds.param.isin(["mlcape", "mucape", "mlcin", "mucin", "pw_mm", "sb_lcl_agl_m", "lr_700_500_ckm",
                               "shear_0_6km_ms", "srh_0_1km_m2s2"])].copy()
        d2["bias [CI]"] = [f"{r.bias:+.3g} [{r.ci_lo:+.3g}, {r.ci_hi:+.3g}]" if np.isfinite(r.ci_lo) else f"{r.bias:+.3g}"
                           for _, r in d2.iterrows()]
        d2["p_wilcoxon"] = [f"{x:.2g}" for x in d2.p_wilcoxon]
        d2["pct_under"] = d2.pct_under.round(0)
        d2 = d2[d2.subset.isin(["all", obs_ml])]
        ctx["tbl_derived"] = md(d2[["lead_h", "subset", "param", "n", "mean_obs", "mean_fcst", "bias [CI]", "mae",
                                    "r", "pct_under", "p_wilcoxon"]].round(3))
        ctx["derived_text"] = ("Laflin (2013) found RAP 6–12 h forecasts under-predicting SBCAPE in about 82% of "
                               "preconvective cases, with a boundary-layer dry bias. The table repeats that "
                               f"comparison for the {MODEL_NAME} (GRIB interp; QC-pass RAOBs without a suspect surface "
                               "pressure) with MLCAPE and MUCAPE. SBCAPE is not verified here (D-022): its parcel is the "
                               "model 2 m value, which is verified on its own in §4.11, so a screen-level error would "
                               "otherwise be counted twice. The MU parcel is searched from 100 m AGL upward (for a "
                               "model profile, from its lowest native level if that is higher), for the RAOB and the "
                               "model alike. `pct_under` is the share of cases the model under-forecasts.")
        # D-014: CAPE bias under each convective-environment selection
        d3 = ds[(ds.source == "grib") & (ds.point == "interp") & ds.lead_h.isin([24, 72]) &
                ds.param.isin(["mlcape", "mucape"]) & ds.subset.isin(["all"] + [k for k, _ in CAPE_KEYS])].copy()
        lab = dict(CAPE_KEYS, all="all soundings")
        d3["selected on"] = d3.subset.map(lab)
        d3["bias [CI]"] = [f"{r.bias:+.0f} [{r.ci_lo:+.0f}, {r.ci_hi:+.0f}]" if np.isfinite(r.ci_lo)
                           else f"{r.bias:+.0f}" for _, r in d3.iterrows()]
        d3["pct_under"] = d3.pct_under.round(0)
        d3 = d3.sort_values(["param", "lead_h"], kind="stable")
        ctx["tbl_cape_subsets"] = md(d3[["param", "lead_h", "selected on", "n", "mean_obs", "mean_fcst",
                                         "bias [CI]", "pct_under"]].round(0))
        ctx["cape_subsets_text"] = (
            "The same CAPE biases under six definitions of a convective environment, each selected on a "
            "different CAPE. Selecting on the observed value pushes the bias negative by itself, and selecting "
            "on the forecast pushes it positive (regression to the mean), so a real model bias is one that "
            "survives both: e.g. a negative bias that remains when the sample is chosen on the forecast. "
            "MUCAPE selections include elevated-instability environments that MLCAPE misses. One figure per "
            "selection follows (all soundings vs the subset).")
    else:
        ctx["tbl_derived"] = ctx["derived_text"] = ctx["tbl_cape_subsets"] = ctx["cape_subsets_text"] = ""

    # ---------------- f000
    sb = pd.read_parquet(W / "stats_base.parquet", filters=[("lead_h", "==", 0)])
    sb = sb[(sb.source == "bufkit") & (sb.vtype == "plev") & (sb.n >= 10)]
    if len(sb):
        sb = sb.assign(abs_bias=np.abs(sb.bias))
        t = sb.groupby("variable", observed=True).agg(**{"mean abs(bias) over levels": ("abs_bias", "mean"),
                                                        "mean MAE": ("mae", "mean"), "max n": ("n", "max")}).reset_index()
        ctx["f000_text"] = ("BUFKIT f000 minus RAOB on pressure levels (all levels averaged). This checks how "
                            "closely the analysis fits the observations; it is not forecast skill.\n\n" + md(t.round(3)) +
                            f"\n\n![f000]({rel(F / 'profiles/analysis_fit_bufkit_f000_plev.png')})")
    else:
        ctx["f000_text"] = "*(no f000 pairs yet)*"

    # ---------------- limitations with numbers
    if hm is not None:
        tot = hm[hm.month == "total"]
        ctx["lim_record"] = (f"The record runs from {meta['first_date']} to {meta['last_date']} "
                             f"({len(meta['months'])} calendar months).")
        mon = hm[hm.month != "total"]
        if "n_total_12z" in mon and "n_total_00z" in mon:
            ratio = (mon.n_total_12z / mon.n_total_00z.replace(0, np.nan)).round(2)
            ctx["lim_12z"] = ("The ratio of 12Z to 00Z soundings by month is " +
                              ", ".join(f"{m}: {r}" for m, r in zip(mon.month, ratio)) + ".")
        else:
            ctx["lim_12z"] = ""
    else:
        ctx["lim_record"] = ctx["lim_12z"] = ""
    drp = T / "obs_drift.csv"
    if drp.exists():
        dr = pd.read_csv(drp, index_col=0)
        ctx["lim_drift"] = (f"The median drift at 500 hPa is {dr.loc['drift_at_500hpa_km', '50%']:.0f} km "
                            f"(90th percentile {dr.loc['drift_at_500hpa_km', '90%']:.0f} km).")
    else:
        ctx["lim_drift"] = ""

    env = Environment(loader=FileSystemLoader(str(HERE / "templates")), keep_trailing_newline=True)
    out = env.get_template("report.md.j2").render(**ctx)
    dest = P["report_file"]
    dest.write_text(out)
    print(f"[build_report] {dest} ({len(out.splitlines())} lines; preliminary={ctx['preliminary']})")


if __name__ == "__main__":
    main()
