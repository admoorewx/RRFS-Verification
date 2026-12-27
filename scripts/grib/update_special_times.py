#!/usr/bin/env python
"""Add every 06Z/18Z launch time in the obs manifest to grib.extra_valid_times_file (D-010, D-510).

Only adds: times already in the file are kept. Run after the obs stage, before the GRIB extraction.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, project_path  # noqa: E402

cfg = load_config()
dest = project_path(cfg["grib"]["extra_valid_times_file"])
man = pd.read_csv(project_path(cfg["obs"]["raw_dir"]) / "manifest.csv", dtype=str)
man = man.drop_duplicates(["wmo", "nominal_time"], keep="last")
t = pd.to_datetime(man.loc[man.status == "ok", "nominal_time"], format="%Y%m%d%H")
found = set(t[t.dt.hour.isin([6, 18])].dt.strftime("%Y-%m-%dT%H:%MZ"))
old = set(pd.read_csv(dest)["valid_time"]) if dest.exists() else set()
pd.DataFrame({"valid_time": sorted(old | found)}).to_csv(dest, index=False)
print(f"[special_times] {len(found - old)} added, {len(old | found)} total in {dest}")
