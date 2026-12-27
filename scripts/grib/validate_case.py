#!/usr/bin/env python
"""Step 5: validate the GRIB extraction for one case.

Checks, for one station / cycle / lead (default OUN, 2026-08-13 00Z, f012):
  A. independent full-field decode: fetch whole messages, let ecCodes find the nearest
     grid point (codes_grib_find_nearest) and compare with the stored nearest corner;
  B. derived Td (from SPFH, Bolton 1980) vs UPP's own DPT field at the nearest corner;
  C. stored nearest corner vs the BUFKIT nearest-point profile (data/processed/bufkit/),
     BUFKIT interpolated to the GRIB pressure levels linearly in ln(p).
Writes outputs/grib/validate_<icao>_<init>_f<lead>.png and .csv, prints a summary.
"""
from __future__ import annotations

import argparse
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.config import load_config, mpath, project_path  # noqa: E402
from common import grib_http as ra  # noqa: E402
from common import model as M  # noqa: E402
from common.lcc_grid import Grid  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--icao", default="OUN")
    ap.add_argument("--init", default="2026081300")
    ap.add_argument("--lead", type=int, default=12)
    a = ap.parse_args()
    cfg = load_config()
    out = project_path(cfg["grib"]["out_dir"])
    init = datetime.strptime(a.init, "%Y%m%d%H").replace(tzinfo=timezone.utc)
    valid = init + pd.Timedelta(hours=int(a.lead))
    tag = f"{a.init}_f{a.lead:03d}"
    prof = pd.read_parquet(out / "profiles" / f"valid_month={valid:%Y-%m}" / f"prof_{tag}.parquet")
    prof = prof[prof.icao == a.icao]
    near = prof[prof.is_nearest].sort_values("pres_hpa", ascending=False).reset_index(drop=True)
    lk = pd.read_csv(out / "station_gridpoints.csv")
    s = lk[(lk.icao == a.icao) & (lk.point == "interp")].iloc[0]
    import json
    grid = Grid(json.loads((out / "grid" / "grid_meta.json").read_text())["grid"])

    # ---- A + B: full-message decode
    import eccodes
    url = M.grib_url(cfg["model"], init, a.lead, "plev")
    msgs, _ = ra.get_index(url)
    levels = near.pres_hpa.values
    want = [m for m in msgs if m.var in ("TMP", "DPT", "SPFH", "UGRD", "VGRD", "HGT")
            and m.level.endswith(" mb") and float(m.level.split()[0]) in set(levels)
            and m.ftime == f"{a.lead} hour fcst"]
    data = ra.fetch_messages(url, want, workers=4)
    rows = {}
    nearest_check = None
    for m in want:
        gid = eccodes.codes_new_from_message(data.pop(m.num))
        nn = eccodes.codes_grib_find_nearest(gid, float(s.stn_lat), float(s.stn_lon))[0]
        rows.setdefault(float(m.level.split()[0]), {})[m.var] = nn["value"]
        nearest_check = (nn["lat"], nn["lon"], nn["index"])
        eccodes.codes_release(gid)
    full = pd.DataFrame(rows).T.sort_index(ascending=False)
    jj, ii = divmod(nearest_check[2], grid.Ni)
    lon_n = nearest_check[1] - 360 if nearest_check[1] > 180 else nearest_check[1]
    ue, ve = grid.to_earth(full.UGRD.values, full.VGRD.values, lon_n)
    cmp_full = pd.DataFrame({
        "pres_hpa": full.index.values,
        "dT_full": near.temp_c.values - (full.TMP.values - 273.15),
        "dZ_full": near.hght_msl_m.values - full.HGT.values,
        "dQ_full_gkg": near.spfh_gkg.values - full.SPFH.values * 1000,
        "dU_full": near.u_ms.values - ue, "dV_full": near.v_ms.values - ve,
        "Td_derived_minus_UPP_DPT": near.dwpt_c.values - (full.DPT.values - 273.15),
    })
    print(f"ecCodes nearest point: lat {nearest_check[0]:.5f} lon {lon_n:.5f} (i={ii}, j={jj}); "
          f"stored nearest corner: ({near.grid_i[0]:.0f},{near.grid_j[0]:.0f}) "
          f"{near.model_lat[0]:.5f},{near.model_lon[0]:.5f}")
    print("A/B max |diff| vs full decode:\n", cmp_full.drop(columns="pres_hpa").abs().max().round(4).to_string())
    ag = near.below_ground.values
    print("B Td(derived)-DPT above ground: mean %.3f, max |.| %.3f C" %
          (cmp_full.Td_derived_minus_UPP_DPT[~ag].mean(), cmp_full.Td_derived_minus_UPP_DPT[~ag].abs().max()))

    # ---- C: BUFKIT
    bdir = mpath("bufkit_cycles_dir")
    bk = None
    for f in sorted(bdir.glob(f"{a.init}.profiles.parquet")):
        b = pd.read_parquet(f)
        b = b[(b.icao == a.icao) & (b.lead_h == a.lead)]
        if len(b):
            bk = b.sort_values("pres_hpa", ascending=False)
            break
    cmp_bk = None
    if bk is not None:
        lp = np.log(bk.pres_hpa.values[::-1])
        interp = lambda v: np.interp(np.log(levels), lp, bk[v].values[::-1], left=np.nan, right=np.nan)
        cmp_bk = pd.DataFrame({"pres_hpa": levels, "below_ground": ag,
                               "dT_bufkit": near.temp_c.values - interp("temp_c"),
                               "dTd_bufkit": near.dwpt_c.values - interp("dwpt_c"),
                               "dU_bufkit": near.u_ms.values - interp("u_ms"),
                               "dV_bufkit": near.v_ms.values - interp("v_ms"),
                               "dZ_bufkit": near.hght_msl_m.values - interp("hght_msl_m")})
        print(f"BUFKIT point: {bk.model_lat.iloc[0]:.3f},{bk.model_lon.iloc[0]:.3f} elev "
              f"{bk.model_elev_m.iloc[0]:.0f} m; GRIB nearest elev {near.model_elev_m[0]:.0f} m")
        print("C GRIB-BUFKIT above ground, mean / max|.|:")
        x = cmp_bk[~cmp_bk.below_ground].drop(columns=["pres_hpa", "below_ground"])
        print(pd.DataFrame({"mean": x.mean(), "maxabs": x.abs().max()}).round(3).to_string())
    else:
        print("C: no BUFKIT data for this case")

    odir = mpath("outputs_dir") / "grib"
    odir.mkdir(parents=True, exist_ok=True)
    res = cmp_full if cmp_bk is None else cmp_full.merge(cmp_bk, on="pres_hpa")
    res.to_csv(odir / f"validate_{a.icao}_{tag}.csv", index=False, float_format="%.4f")

    # ---- plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker  # noqa: F401
    blue, orange, ink, ink2 = "#257de0", "#f47230", "#191919", "#666666"
    fig, ax = plt.subplots(1, 3, figsize=(13, 6), sharey=True)
    pa = near[~near.below_ground]
    for k, (col, lab) in enumerate([("temp_c", "T"), ("dwpt_c", "Td")]):
        ax[0].plot(pa[col], pa.pres_hpa, color=blue, lw=2, ls="-" if k == 0 else "--",
                   label=f"GRIB nearest {lab}")
        if bk is not None:
            ax[0].plot(bk[col], bk.pres_hpa, color=orange, lw=1.5, ls="-" if k == 0 else "--",
                       label=f"BUFKIT {lab}")
    ax[0].set_xlabel("°C")
    ax[0].set_title("Temperature and dewpoint")
    for k, (col, lab) in enumerate([("u_ms", "u"), ("v_ms", "v")]):
        ax[1].plot(pa[col], pa.pres_hpa, color=blue, lw=2, ls="-" if k == 0 else "--", label=f"GRIB {lab}")
        if bk is not None:
            ax[1].plot(bk[col], bk.pres_hpa, color=orange, lw=1.5, ls="-" if k == 0 else "--",
                       label=f"BUFKIT {lab}")
    ax[1].set_xlabel("m s⁻¹ (earth-relative)")
    ax[1].set_title("Wind components")
    ok = ~ag
    ax[2].plot(cmp_full.Td_derived_minus_UPP_DPT[ok], levels[ok], color=blue, lw=2,
               label="Td from SPFH − UPP DPT")
    if cmp_bk is not None:
        ax[2].plot(cmp_bk.dT_bufkit[ok], levels[ok], color=orange, lw=1.5, label="T: GRIB − BUFKIT")
        ax[2].plot(cmp_bk.dTd_bufkit[ok], levels[ok], color=orange, lw=1.5, ls="--", label="Td: GRIB − BUFKIT")
    ax[2].axvline(0, color=ink2, lw=0.8)
    ax[2].set_xlabel("difference (°C)")
    ax[2].set_title("Differences")
    for x in ax:
        x.set_yscale("log")
        x.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        x.set_ylim(1000, 100)
        x.set_yticks([1000, 850, 700, 500, 400, 300, 200, 100])
        x.set_yticklabels(["1000", "850", "700", "500", "400", "300", "200", "100"])
        x.grid(color="#e6e6e6", lw=0.6)
        for sp in ("top", "right"):
            x.spines[sp].set_visible(False)
        x.legend(frameon=False, fontsize=8, labelcolor=ink)
    ax[0].set_ylabel("pressure (hPa)")
    fig.suptitle(f"{a.icao}  {cfg['model']['name']} init {init:%Y-%m-%d %HZ} f{a.lead:03d}: GRIB nearest grid point vs "
                 f"BUFKIT and UPP DPT (above-ground levels)", color=ink)
    fig.tight_layout()
    fig.savefig(odir / f"validate_{a.icao}_{tag}.png", dpi=130)
    print("wrote", odir / f"validate_{a.icao}_{tag}.png")


if __name__ == "__main__":
    main()
