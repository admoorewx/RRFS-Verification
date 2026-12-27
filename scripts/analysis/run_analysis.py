"""Single entry point for the analysis stage (Phase 4): regenerates every table, figure and the report from
the model's pairs (profile paths.pairs_dir) with one command. Model: env VERIF_MODEL or --model.

    ~/miniconda3/envs/rrfs_verif/bin/python scripts/analysis/run_analysis.py [--final] [--workers N]

Steps (each a separate process, so memory is released between them):
  1. reduce_pairs.py   streaming pass over the error tables -> sums, histograms, per-day sums, layer table
  2. summarize.py      statistics tables (bias/MAE/RMSE, Wilcoxon, day-block bootstrap CI, n_eff, breakpoints)
  3. tables_counts.py  sample-size tables
  4. fig_profiles.py   vertical profiles, stratifications, lead dependence
  5. fig_maps.py       per-station bias maps + sample-size map
     fig_maps_derived.py  per-station bias maps of derived parameters (CAPE, CIN, shear, SRH, ...; D-017)
     fig_launch_hour.py   bias/MAE by launch hour 00Z vs 12Z vs 18Z, with a launch-timing check (D-019)
     fig_surface.py       screen-level (2 m / 10 m) verification vs the RAOB surface ob, apart from the soundings (D-022)
  6. fig_five.py       five-estimates question, BUFKIT vs GRIB
  7. fig_derived.py    derived parameters (Laflin-style)
     fig_engines.py    MetPy vs SHARPlib derived parameters (D-018; needs derived_engines.use: both)
  8. fig_regime_bins.py  bias binned by environment (sfc T, 0.1-1 km w, 5-10 km wind, MLCAPE, 0.1-2 km RH; D-015, D-024)
     fig_worst_soundings.py  the 20 largest-error soundings per base variable: skew-T, hodograph (D-020)
  9. build_report.py   the report (profile paths.report_file)
Directory overrides (--pairs-dir, --out-dir, --work-dir, --report-dir, --obs-dir) are passed to every step.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["reduce_pairs", "summarize", "tables_counts", "fig_profiles", "fig_maps", "fig_maps_derived", "fig_launch_hour", "fig_surface", "fig_five",
         "fig_derived", "fig_engines", "fig_regime_bins", "fig_worst_soundings", "build_report"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for o in ("--pairs-dir", "--out-dir", "--work-dir", "--report-dir", "--obs-dir"):
        ap.add_argument(o, default=None)
    ap.add_argument("--model", default=None, help="model profile id (config/models/<id>.yaml); default env "
                    "VERIF_MODEL, else config.yaml model_profile")
    ap.add_argument("--workers", type=int, default=1, help="parallel dates in reduce_pairs (~1.5 GB RAM each)")
    ap.add_argument("--final", action="store_true", help="drop the PRELIMINARY label from the report")
    ap.add_argument("--skip-reduce", action="store_true", help="reuse existing sums (figure/report tweaks only)")
    ap.add_argument("--from-step", choices=STEPS, default=None, help="start at this step")
    a = ap.parse_args()
    if a.model:              # inherited by every step
        os.environ["VERIF_MODEL"] = a.model
    common = []
    for k in ("pairs_dir", "out_dir", "work_dir", "report_dir", "obs_dir"):
        v = getattr(a, k)
        if v:   # absolute: the steps run with cwd = scripts/analysis
            common += [f"--{k.replace('_', '-')}", str(Path(v).resolve())]
    steps = STEPS[STEPS.index(a.from_step):] if a.from_step else list(STEPS)
    if a.skip_reduce and "reduce_pairs" in steps:
        steps.remove("reduce_pairs")
    t0 = time.time()
    for s in steps:
        cmd = [sys.executable, str(HERE / f"{s}.py")] + common
        if s == "reduce_pairs":
            cmd += ["--workers", str(a.workers)]
        if s == "build_report" and a.final:
            cmd += ["--final"]
        print(f"=== [analysis] {s} ({(time.time() - t0) / 60:.1f} min)", flush=True)
        r = subprocess.run(cmd, cwd=HERE)
        if r.returncode:
            sys.exit(f"[analysis] step {s} failed (exit {r.returncode})")
    print(f"=== [analysis] done in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
