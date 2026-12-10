"""Cross-validate the AWS BUFR decoder against IEM BUFKIT text files (same cycle, same station).

  python scripts/bufkit/validate_iem.py --cycles 2026082000 2026100112 --sids oun klbf mpx kslc
         [--plot-cycle 2026082000 --plot-sid oun --plot-lead 12]

Writes outputs/bufkit/validation_iem_vs_aws.csv (per cycle/station/variable: n, max |diff|, mean diff)
and outputs/bufkit/example_profile_{sid}_{cycle}_f{lead}.png.
IEM file name = lower-case BUFR RPID (see the model station map, profile paths.station_map).
"""
from __future__ import annotations

import argparse
import sys
import tarfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bufr_station import STATION_MAP, member_id  # noqa: E402
from common.config import load_config, mpath  # noqa: E402
from decode_aws import AWS_DIR, decode_station, finalize  # noqa: E402
from iem_buf import fetch, parse  # noqa: E402

OUTDIR = mpath("outputs_dir") / "bufkit"
VARS = ["pres_hpa", "hght_msl_m", "temp_c", "dwpt_c", "u_ms", "v_ms", "omega_pas"]


def aws_station(cycle: str, bufr_id: str, meta: dict) -> pd.DataFrame:
    with tarfile.open(AWS_DIR / cycle / "bufrsnd_sel.tar.gz", "r:gz") as tf:
        for ti in tf:
            if member_id(ti.name) == bufr_id:
                p, _ = decode_station(tf.extractfile(ti).read(), None, [meta])
                return finalize(p[0], datetime.strptime(cycle, "%Y%m%d%H"))
    raise KeyError(bufr_id)


def compare(cycle: str, sid: str, smap: pd.DataFrame):
    row = smap[smap.bufr_rpid.str.lower() == sid].iloc[0].to_dict()
    a = aws_station(cycle, row["bufr_id"], row)
    path = fetch(cycle, sid)
    if path is None:
        return None, None, None
    b, _ = parse(path)
    m = a.merge(b, on=["lead_h", "level"], suffixes=("_aws", "_iem"))
    out = []
    for v in VARS:
        d = (m[f"{v}_aws"] - m[f"{v}_iem"]).astype("f8")
        out.append(dict(cycle=cycle, sid=sid, bufr_id=row["bufr_id"], var=v, n=int(d.notna().sum()),
                        max_abs_diff=float(np.nanmax(np.abs(d))) if d.notna().any() else np.nan,
                        mean_diff=float(np.nanmean(d)) if d.notna().any() else np.nan,
                        n_aws=len(a), n_iem=len(b),
                        hdr_match=bool(np.isclose(a.model_lat.iloc[0], b.model_lat.iloc[0]) and
                                       np.isclose(a.model_lon.iloc[0], b.model_lon.iloc[0]) and
                                       np.isclose(a.model_elev_m.iloc[0], b.model_elev_m.iloc[0]))))
    return pd.DataFrame(out), a, b


def plot(a: pd.DataFrame, b: pd.DataFrame, title: str, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker  # noqa: F401
    blue, orange, ink, ink2 = "#257de0", "#f47230", "#191919", "#666666"
    fig, axs = plt.subplots(1, 2, figsize=(10, 6.5), sharey=True, gridspec_kw={"width_ratios": [2, 1]})
    a = a[a.pres_hpa >= 100]
    b = b[b.pres_hpa >= 100]
    ax = axs[0]
    ax.plot(a.temp_c, a.pres_hpa, color=blue, lw=2, label="T, AWS BUFR (decoded)")
    ax.plot(a.dwpt_c, a.pres_hpa, color=blue, lw=2, ls="--", label="Td, AWS BUFR (from q)")
    ax.plot(b.temp_c, b.pres_hpa, color=orange, lw=0, marker="o", ms=4, mfc="none", label="T, IEM .buf")
    ax.plot(b.dwpt_c, b.pres_hpa, color=orange, lw=0, marker="s", ms=4, mfc="none", label="Td, IEM .buf")
    ax.set_xlabel("Temperature / dewpoint (°C)", color=ink)
    ax.set_ylabel("Pressure (hPa)", color=ink)
    ax.set_yscale("log")
    ax.invert_yaxis()
    ticks = [1000, 850, 700, 500, 400, 300, 200, 100]
    ax.set_yticks(ticks)
    ax.set_yticklabels([str(t) for t in ticks])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    ax2 = axs[1]
    ax2.plot(np.hypot(a.u_ms, a.v_ms) / 0.514444, a.pres_hpa, color=blue, lw=2, label="AWS")
    ax2.plot(np.hypot(b.u_ms, b.v_ms) / 0.514444, b.pres_hpa, color=orange, lw=0, marker="o", ms=4, mfc="none",
             label="IEM")
    ax2.set_xlabel("Wind speed (kt)", color=ink)
    ax2.legend(frameon=False, fontsize=9)
    for x in axs:
        x.grid(color="#e6e6e6", lw=0.6)
        for s in ("top", "right"):
            x.spines[s].set_visible(False)
        x.tick_params(colors=ink2)
    fig.suptitle(title, color=ink, fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cycles", nargs="+", required=True)
    ap.add_argument("--sids", nargs="+", default=["oun", "klbf", "mpx", "kslc"])
    ap.add_argument("--plot-cycle", default=None)
    ap.add_argument("--plot-sid", default="oun")
    ap.add_argument("--plot-lead", type=int, default=12)
    args = ap.parse_args()
    smap = pd.read_csv(STATION_MAP, dtype={"bufr_id": str})
    smap = smap[smap.role == "primary"]
    res = []
    keep = {}
    for c in args.cycles:
        for s in args.sids:
            r, a, b = compare(c, s, smap)
            if r is None:
                print("no IEM file", c, s)
                continue
            res.append(r)
            keep[(c, s)] = (a, b)
    df = pd.concat(res, ignore_index=True)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUTDIR / "validation_iem_vs_aws.csv", index=False)
    print(df.groupby("var")[["n", "max_abs_diff", "mean_diff"]].agg({"n": "sum", "max_abs_diff": "max",
                                                                    "mean_diff": "mean"}).to_string())
    print("headers match:", df.hdr_match.all(), "| level-count match:", (df.n_aws == df.n_iem).all())
    pc = args.plot_cycle or args.cycles[0]
    if (pc, args.plot_sid) in keep:
        a, b = keep[(pc, args.plot_sid)]
        L = args.plot_lead
        a1, b1 = a[a.lead_h == L], b[b.lead_h == L]
        vt = a1.valid_time.iloc[0]
        title = (f"{load_config()['model']['name']} nearest-point sounding, {args.plot_sid.upper()} (BUFR {a1.bufr_id.iloc[0]}, "
                 f"{a1.model_lat.iloc[0]:.2f}, {a1.model_lon.iloc[0]:.2f}, {a1.model_elev_m.iloc[0]:.0f} m)\n"
                 f"init {pc[:8]} {pc[8:]}Z, f{L:02d}, valid {vt:%Y-%m-%d %HZ}; AWS decode vs IEM BUFKIT")
        plot(a1, b1, title, OUTDIR / f"example_profile_{args.plot_sid}_{pc}_f{L:02d}.png")


if __name__ == "__main__":
    main()
