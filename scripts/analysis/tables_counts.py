"""Sample-size tables (deliverable 6).

Reads the obs stage's soundings_meta.parquet (and its counts_inventory_*.csv if present: the full UWyo inventory,
reused rather than recomputed) and the pairing stage's pairs_index.parquet / regimes.parquet. Writes
outputs/analysis/tables/:
  obs_counts_by_station.csv, obs_counts_by_hour_month.csv, obs_qc_flags.csv, obs_drift.csv,
  pair_counts_by_lead_source.csv, regime_counts.csv, inventory_by_station.csv (copy, if available)
"""
from __future__ import annotations

import argparse
import shutil

import numpy as np
import pandas as pd

from an_common import parse_args_common, paths, project_path
from scripts.common.model import canon_source

HOURS = {0: "00", 12: "12", 18: "18"}


def hour_class(h):
    return HOURS.get(int(h), "other")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    T = P["tab"]
    st = pd.read_csv(project_path(cfg["stations_file"]), dtype={"wmo": str})
    mp = P["obs"] / "soundings_meta.parquet"
    if mp.exists():
        m = pd.read_parquet(mp)
        m["wmo"] = m.wmo.astype(str)
        m["hour_class"] = m.nominal_time.dt.hour.map(hour_class)
        m["month"] = m.nominal_time.dt.strftime("%Y-%m")
        g = m.groupby("wmo")
        bys = pd.DataFrame({"n_total": g.size(), "n_qc_pass": g.qc_pass.sum(),
                            **{f"n_{h}z": m[m.hour_class == h].groupby("wmo").size() for h in ("00", "12", "18")},
                            "n_otherz": m[m.hour_class == "other"].groupby("wmo").size()}).fillna(0).astype(int)
        bys["frac_18z"] = bys.n_18z / bys.n_total.replace(0, np.nan)
        bys["pct_qc_pass"] = 100 * bys.n_qc_pass / bys.n_total.replace(0, np.nan)
        bys = st[["wmo", "icao", "lat", "lon", "verified"]].merge(bys.reset_index(), on="wmo", how="left")
        bys[["n_total", "n_qc_pass"]] = bys[["n_total", "n_qc_pass"]].fillna(0).astype(int)
        bys.sort_values("icao").to_csv(T / "obs_counts_by_station.csv", index=False, float_format="%.3g")
        hm = m.pivot_table(index="month", columns="hour_class", values="qc_pass", aggfunc=["size", "sum"],
                           fill_value=0)
        hm.columns = [f"{'n_total' if a_ == 'size' else 'n_qc_pass'}_{b}z" for a_, b in hm.columns]
        hm.loc["total"] = hm.sum()
        hm.to_csv(T / "obs_counts_by_hour_month.csv")
        flags = [c for c in m.columns if c.startswith("qc_") and m[c].dtype == bool]
        pd.DataFrame({"flag": flags, "n_true": [int(m[c].sum()) for c in flags],
                      "pct": [100 * m[c].mean() for c in flags]}).to_csv(T / "obs_qc_flags.csv", index=False,
                                                                       float_format="%.2f")
        dr = m[m.qc_pass][["drift_at_500hpa_km", "max_drift_km"]].describe(percentiles=[.5, .9, .99]).T
        dr.to_csv(T / "obs_drift.csv", float_format="%.1f")
    for f in ("counts_inventory_by_station.csv", "counts_inventory_by_month.csv",
              "counts_inventory_by_nominal_hour.csv"):
        if (P["obs"] / f).exists():
            shutil.copy(P["obs"] / f, T / f.replace("counts_", "obs_"))
    pi = P["pairs"] / "pairs_index.parquet"
    if pi.exists():
        p = pd.read_parquet(pi, columns=["source", "point", "lead_h", "qc_pass", "model_conv", "hour_class",
                                         "wmo", "nominal_time", "estimate_type"])
        p = p[p.estimate_type.astype(str) == "model"] if "estimate_type" in p else p
        p["source"] = canon_source(p["source"])          # legacy IDs (D-016)
        p["point"] = p.point.astype(str).replace({"c00": "corner", "c10": "corner", "c01": "corner",
                                                  "c11": "corner"})
        p = p.drop_duplicates(["source", "point", "lead_h", "wmo", "nominal_time"])
        pc = p.groupby(["source", "point", "lead_h"], observed=True).agg(
            n_pairs=("qc_pass", "size"), n_qc_pass=("qc_pass", "sum"), n_model_conv=("model_conv", "sum"),
            n_stations=("wmo", "nunique")).reset_index()
        hc = p[p.qc_pass].pivot_table(index=["source", "point", "lead_h"], columns="hour_class", values="wmo",
                                      aggfunc="size", fill_value=0, observed=True)
        hc.columns = [f"n_qc_{c}z" for c in hc.columns]
        pc = pc.merge(hc.reset_index(), on=["source", "point", "lead_h"], how="left")
        pc.to_csv(T / "pair_counts_by_lead_source.csv", index=False)
    rp = P["pairs"] / "regimes.parquet"
    if rp.exists():
        r = pd.read_parquet(rp)
        rc = r.groupby(["regime", "hour_class"]).size().unstack(fill_value=0)
        rc["total"] = rc.sum(1)
        rc["n_qc_pass"] = r[r.qc_pass].groupby("regime").size()
        rc.to_csv(T / "regime_counts.csv")
    print(f"[tables_counts] written to {T}")


if __name__ == "__main__":
    main()
