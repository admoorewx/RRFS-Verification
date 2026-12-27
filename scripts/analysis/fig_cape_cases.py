"""Skew-T sanity check of the low CAPE bias: RAOB and RRFS side by side with their ML and MU parcel traces.

Sample: as fig_cape_pct_error.py (GRIB interp, observed MLCAPE >= 500 J/kg), one lead (default 24 h). Cases are chosen
by rule, not by eye: the soundings whose MLCAPE and MUCAPE percent errors are together closest to a target percentile
of that sample (N_TYPICAL at the median, N_LARGE at the 10th percentile), each from a different station and day.

The profiles are the 100-m grids the pairing stage used (obs cache; build_pairs.grid_model on the archived GRIB column),
and the parcels are SHARPlib's, set up as in derived_sharplib.compute. Every recomputed CAPE/CIN is checked against
derived.parquet; a mismatch stops the script.

  figures/worst/cape_low_bias/<typical|large-error>N_<ICAO>_<YYYYmmddHH>_fLL.png
  tables/cape_low_bias_cases.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import fig_cape_pct_error as FC
import fig_derived as FD
from an_common import CAT, TEXT2, cape_thr, load_json, parse_args_common, paths, setup_mpl, stamp
from scripts.pair import build_pairs as BP
from scripts.pair import derived as dmod
from scripts.pair import derived_sharplib as smod

plt = setup_mpl()
N_TYPICAL, N_LARGE = 4, 2
PCL = {"ml": ("ML", CAT[0]), "mu": ("MU", "#8f1d5e")}
C_T, C_TD = "#d63a3b", "#008a17"
TOL = 1.0                                   # J/kg, recomputed vs stored


def choose(g):
    x = g[["pct_sharplib_mlcape", "pct_sharplib_mucape"]]
    iqr = x.quantile(.75) - x.quantile(.25)
    out, wmo, day = [], set(), set()
    for kind, q, n in (("typical", .5, N_TYPICAL), ("large-error", .1, N_LARGE)):
        dist = np.sqrt((((x - x.quantile(q)) / iqr) ** 2).sum(axis=1)).sort_values()
        k = 0
        for i in dist.index:
            r = g.loc[i]
            if r.wmo in wmo or r.day in day:
                continue
            k += 1; wmo.add(r.wmo); day.add(r.day); out.append((kind, k, r))
            if k == n:
                break
    return out


def profiles(P, cfg, r, grib_files):
    """(obs A, model A, model MU floor): the AGL grids used for the derived parameters."""
    Zl, Pl = BP.grids(cfg)
    vns, ins = (int(BP.to_ns([t])[0]) for t in (r.nominal_time, r.init_time))
    o = np.load(P["pairs"] / "cache" / "obs" / f"{pd.Timestamp(r.nominal_time):%Y%m}_{int(r.wmo)}.npz")
    Ao = o["agl"][np.flatnonzero(o["nominal_ns"] == vns)[0]]
    f = grib_files[(grib_files.init_ns == ins) & (grib_files.lead == int(r.lead_h))]
    pr = [q for q in BP.load_grib_for(f, {vns: {int(r.wmo)}}) if q["meta"]["point"] == "interp"][0]
    Am, _, _, _, zbot = BP.grid_model(*(pr[k] for k in ("z", "p", "t", "td", "q", "u", "v", "sfc")), Zl, Pl)
    return Zl, Ao, Am, zbot


def parcels(Z, A, dcfg, mu_min):
    """Profile (Td filled as for the CAPE calculation), its Tv, and the ML/MU parcels with their Tv traces."""
    from nwsspc.sharp.calc import layer, parcel, thermo
    f32 = lambda a: np.ascontiguousarray(a, dtype="f4")                                      # noqa: E731
    z, p, t, td = (np.asarray(a, "f8") for a in (Z, A[BP.I_P], A[BP.I_T], A[BP.I_TD]))
    n = dmod._contig(p, t)
    tdn = dmod._moist_prep(z, p, t, td, n, dcfg)
    pres, hght, tk, tdk = f32(p[:n] * 100), f32(z[:n]), f32(t[:n] + 273.15), f32(tdn + 273.15)
    mixr = thermo.mixratio(pres, tdk); tv = thermo.virtual_temperature(tk, mixr)
    lifter = smod._lifter()
    k0 = dmod.mu_start(z[:n], mu_min)
    p0 = float(pres[0])
    ml = parcel.Parcel.mixed_layer_parcel(layer.PressureLayer(p0, p0 - 100 * dcfg["ml_depth_hpa"]), pres,
                                          thermo.theta(pres, tk), mixr)
    mu = parcel.Parcel.most_unstable_parcel(layer.PressureLayer(float(pres[k0]), p0 - 100 * dcfg["mu_depth_hpa"]),
                                            lifter, pres, hght, tk, tv, tdk)
    vals = smod.compute(Z, A[BP.I_P], A[BP.I_T], A[BP.I_TD], A[BP.I_U], A[BP.I_V], dcfg, mu_min)
    out = {}
    for tag, pc in (("ml", ml), ("mu", mu)):
        tr = np.array(pc.lift_parcel(lifter, pres), "f8") - 273.15
        tr[(tr < -150) | (pres > pc.pres + 1)] = np.nan
        out[tag] = dict(trace=tr, p=pc.pres / 100, t=pc.tmpk - 273.15, td=pc.dwpk - 273.15,
                        z=float(np.interp(-np.log(pc.pres), -np.log(pres.astype("f8")), z[:n])),
                        cape=vals[f"{tag}cape"], cin=vals[f"{tag}cin"])
    return dict(p=p[:n], t=t[:n], td=td[:n], tv=np.array(tv, "f8") - 273.15, pcl=out)


def check(r, ob, md):
    for tag in PCL:
        for v in ("cape", "cin"):
            c = f"sharplib_{tag}{v}"
            f, o = float(r[c]), float(r[c] - r[f"d_{c}"])
            for who, a, b in (("obs", ob["pcl"][tag][v], o), ("model", md["pcl"][tag][v], f)):
                if not (abs(a - b) <= TOL):
                    raise SystemExit(f"{r.icao} {r.nominal_time} {who} {tag}{v}: recomputed {a:.1f}, stored {b:.1f}")


def panel(fig, rect, S, title, ref=None):
    from metpy.plots import SkewT
    from metpy.units import units
    sk = SkewT(fig, rotation=45, rect=rect)
    pl = lambda p, x, **k: sk.plot(p * units.hPa, x * units.degC, **k)                       # noqa: E731
    sk.plot_dry_adiabats(lw=0.5, alpha=0.2); sk.plot_moist_adiabats(lw=0.5, alpha=0.2)
    if ref is not None:
        pl(ref["p"], ref["t"], color="#a8a8a8", lw=1.6, label="RAOB T, Td"); pl(ref["p"], ref["td"], color="#a8a8a8", lw=1.6)
    pl(S["p"], S["t"], color=C_T, lw=2, label="T"); pl(S["p"], S["td"], color=C_TD, lw=2, label="Td")
    pl(S["p"], S["tv"], color=C_T, lw=1, ls=":", label="Virtual T")
    for tag, (lab, c) in PCL.items():
        q = S["pcl"][tag]
        pl(S["p"], q["trace"], color=c, lw=1.8, ls="--", label=f"{lab} parcel (virtual T)")
        sk.ax.plot([q["t"], q["td"]], [q["p"]] * 2, "o", color=c, ms=5, mec="white", mew=0.8, zorder=6)
    sk.ax.set_xlim(-35, 45); sk.ax.set_ylim(1030, 100)
    sk.ax.set_xlabel("Temperature (°C)"); sk.ax.set_ylabel("Pressure (hPa)" if ref is None else "")
    sk.ax.set_title(title, loc="left")
    sk.ax.legend(loc="upper right", fontsize=7.5, frameon=True, framealpha=0.9, edgecolor="none")
    lines = [f"{'':3}{'CAPE':>6}{'CIN':>6}   start (AGL)         T / Td (°C)"]
    for tag, (lab, _) in PCL.items():
        q = S["pcl"][tag]
        lev = "100-hPa mean      " if tag == "ml" else f"{q['z']:4.0f} m ({q['p']:.0f} hPa)"
        lines.append(f"{lab:3}{q['cape']:6.0f}{q['cin']:6.0f}   {lev:18}  {q['t']:.1f} / {q['td']:.1f}")
    fig.text(rect[0], 0.105, "\n".join(lines), family="monospace", fontsize=9, va="top")


def case_fig(kind, k, r, ob, md, meta, od):
    fig = plt.figure(figsize=(13, 8.6))
    panel(fig, (0.05, 0.17, 0.43, 0.70), ob, "Observed (RAOB)")
    panel(fig, (0.54, 0.17, 0.43, 0.70), md, f"RRFS {int(r.lead_h)} h forecast (GRIB interp)", ref=ob)
    fig.text(0.01, 0.955, f"Low CAPE bias, {kind} case {k}: {r.icao} {pd.Timestamp(r.nominal_time):%Y-%m-%d %HZ}",
             fontsize=13, fontweight="bold", va="bottom")
    e = {t: (r[f"pct_sharplib_{t}cape"], r[f"pct_metpy_{t}cape"]) for t in PCL}
    where = "near the median error" if kind == "typical" else "near the 10th percentile of error"
    fig.text(0.01, 0.948, f"Error with SHARPlib: MLCAPE {e['ml'][0]:+.0f}%, MUCAPE {e['mu'][0]:+.0f}%  (MetPy: "
             f"{e['ml'][1]:+.0f}%, {e['mu'][1]:+.0f}%). Chosen {where}. CAPE and CIN in J/kg, SHARPlib. "
             f"Dots = parcel start T and Td.", fontsize=8.5, color=TEXT2, va="top")
    stamp(fig, meta, y=0.02)
    out = od / f"{kind}{k}_{r.icao}_{pd.Timestamp(r.nominal_time):%Y%m%d%H}_f{int(r.lead_h):02d}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    ap.add_argument("--lead", type=int, default=24)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    d = FD.load(P, cfg)
    g, _ = FC.sample(d, ["sharplib", "metpy"], cape_thr(cfg))
    g = g[g.lead_h == a.lead].reset_index(drop=True)
    g["icao"] = g.icao.astype(str)
    od = P["fig"] / "worst" / "cape_low_bias"; od.mkdir(parents=True, exist_ok=True)
    meta, dcfg, files = load_json(P["work"] / "reduce_meta.json"), cfg["pairs"]["derived"], BP.list_grib(cfg)
    rows, made = [], []
    for kind, k, r in choose(g):
        Z, Ao, Am, zbot = profiles(P, cfg, r, files)
        ob, md = parcels(Z, Ao, dcfg, None), parcels(Z, Am, dcfg, zbot)
        check(r, ob, md)
        made.append(case_fig(kind, k, r, ob, md, meta, od)); print(made[-1])
        row = dict(kind=kind, k=k, icao=r.icao, nominal_time=r.nominal_time, lead_h=a.lead, model_conv=r.model_conv)
        for t in PCL:
            for who, S in (("obs", ob), ("rrfs", md)):
                q = S["pcl"][t]
                row.update({f"{who}_{t}cape": q["cape"], f"{who}_{t}cin": q["cin"], f"{who}_{t}_start_m": q["z"],
                            f"{who}_{t}_t": q["t"], f"{who}_{t}_td": q["td"]})
            m = f"metpy_{t}cape"
            row[f"obs_metpy_{t}cape"], row[f"rrfs_metpy_{t}cape"] = r[m] - r[f"d_{m}"], r[m]
        rows.append(row)
    pd.DataFrame(rows).to_csv(P["tab"] / "cape_low_bias_cases.csv", index=False, float_format="%.1f")
    print(f"[fig_cape_cases] {len(made)} figures from {len(g)} soundings; all CAPE/CIN checks passed")


if __name__ == "__main__":
    main()
