"""Single entry point for the analysis stage (Phase 4): regenerates every table, figure and the report from
data/processed/pairs/ with one command.

    ~/miniconda3/envs/rrfs_verif/bin/python scripts/analysis/run_analysis.py [--final] [--workers N]

Steps (each a separate process, so memory is released between them):
  1. reduce_pairs.py   streaming pass over the error tables -> sums, histograms, per-day sums, layer table
  2. summarize.py      statistics tables (bias/MAE/RMSE, Wilcoxon, day-block bootstrap CI, n_eff, breakpoints)
  3. tables_counts.py  sample-size tables
  4. fig_profiles.py   vertical profiles, stratifications, lead dependence
  5. fig_maps.py       per-station bias maps + sample-size map
  6. fig_five.py       five-estimates question, BUFKIT vs GRIB
  7. fig_derived.py    derived parameters (Laflin-style)
  8. build_report.py   reports/RRFS_verification_report.md
Directory overrides (--pairs-dir, --out-dir, --work-dir, --report-dir, --obs-dir) are passed to every step.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["reduce_pairs", "summarize", "tables_counts", "fig_profiles", "fig_maps", "fig_five", "fig_derived",
         "build_report"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for o in ("--pairs-dir", "--out-dir", "--work-dir", "--report-dir", "--obs-dir"):
        ap.add_argument(o, default=None)
    ap.add_argument("--workers", type=int, default=1, help="parallel dates in reduce_pairs (~1.5 GB RAM each)")
    ap.add_argument("--final", action="store_true", help="drop the PRELIMINARY label from the report")
    ap.add_argument("--skip-reduce", action="store_true", help="reuse existing sums (figure/report tweaks only)")
    ap.add_argument("--from-step", choices=STEPS, default=None, help="start at this step")
    a = ap.parse_args()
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
