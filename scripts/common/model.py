"""The model under test: profile loading, per-model paths, archive keys, cycle schedule, domain, source IDs.

Every model-specific value comes from config/models/<id>.yaml (logbook D-016). The active profile is
config.yaml `model_profile`, overridden by the environment variable VERIF_MODEL, so the whole pipeline can be
pointed at another model with e.g.  VERIF_MODEL=hrrr bash scripts/run_pipeline.sh

load_config() (common/config.py) merges the profile into the config dict:
  cfg["model"]          the profile itself (id, name, grid, grib, bufkit, report, ...)
  cfg["paths"]          resolved data/output locations (model_paths)
  cfg["model_phases"], cfg["breakpoints_to_test"], cfg["grib"]["out_dir"], cfg["pairs"]["out_dir"]
                        filled from the profile under the keys the stages have always used. The pairing stage
                        fingerprints these, so for an unchanged profile its cache stays valid.
"""
from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
MODELS_DIR = PROJECT_ROOT / "config" / "models"

# --------------------------------------------------------------------------- source IDs
# Generic IDs written by the pairing stage. The legacy (RRFS-era) IDs still found in stored tables are mapped to
# them on read with canon_source(), so old and new tables mix freely (user decision, D-016).
GRIB, BUFKIT, BUFKIT_TM = "grib", "bufkit", "bufkit_tm"
SOURCES = [GRIB, BUFKIT, BUFKIT_TM]
LEGACY_SOURCE = {"grib3km": GRIB, "bufkit_aws": BUFKIT, "bufkit_aws_tm": BUFKIT_TM}


def canon_source(s):
    """Generic source ID for a (possibly legacy) one; works on a str, a list, or a pandas Series."""
    if isinstance(s, str):
        return LEGACY_SOURCE.get(s, s)
    if hasattr(s, "map") and hasattr(s, "astype"):          # pandas Series / Index
        return s.astype(str).map(lambda x: LEGACY_SOURCE.get(x, x))
    return [LEGACY_SOURCE.get(x, x) for x in s]


def source_names_on_disk(generic):
    """Every ID a stored table may use for these generic sources (for row filters before canon_source)."""
    gen = [generic] if isinstance(generic, str) else list(generic)
    return gen + [k for k, v in LEGACY_SOURCE.items() if v in gen]


# --------------------------------------------------------------------------- profile
def active_model_id(cfg: dict) -> str:
    return os.environ.get("VERIF_MODEL") or cfg.get("model_profile") or "rrfs"


def load_profile(model_id: str) -> dict:
    p = MODELS_DIR / f"{model_id}.yaml"
    if not p.exists():
        have = sorted(x.stem for x in MODELS_DIR.glob("*.yaml"))
        raise FileNotFoundError(f"model profile {p} not found (available: {', '.join(have) or 'none'})")
    with open(p) as f:
        prof = yaml.safe_load(f)
    if prof.get("id") != model_id:
        raise ValueError(f"{p}: id '{prof.get('id')}' does not match the file name")
    return prof


PATH_DEFAULTS = {   # {id} = profile id; relative to the project root
    "grib_dir": "data/processed/{id}/grib",
    "bufkit_raw_dir": "data/raw/{id}/bufkit",
    "bufkit_dir": "data/processed/{id}/bufkit",
    "bufkit_cycles_dir": "data/processed/{id}/bufkit/cycles",
    "bufkit_file_stem": "bufkit",
    "pairs_dir": "data/processed/{id}/pairs",
    "analysis_work_dir": "data/processed/{id}/analysis",
    "outputs_dir": "outputs/{id}",
    "report_file": "reports/{id}_verification_report.md",
    "station_map": "config/models/{id}/bufkit_station_map.csv",
    "bufkit_extra_ids": "config/models/{id}/bufkit_extra_ids.csv",
}


def model_paths(prof: dict) -> dict:
    """Data/output locations for this model (strings, relative to the project root unless absolute)."""
    given = prof.get("paths") or {}
    unknown = set(given) - set(PATH_DEFAULTS)
    if unknown:
        raise ValueError(f"profile {prof['id']}: unknown paths keys {sorted(unknown)}")
    return {k: str(given.get(k, v)).format(id=prof["id"]) for k, v in PATH_DEFAULTS.items()}


def apply_profile(cfg: dict, model_id: str | None = None) -> dict:
    """Merge the active profile into a freshly loaded config.yaml dict (see the module docstring)."""
    mid = model_id or active_model_id(cfg)
    prof = load_profile(mid)
    paths = model_paths(prof)
    cfg["model"] = prof
    cfg["paths"] = paths
    # keys the stages have always read; the pairing cache fingerprints model_phases and the pairs section
    cfg["model_phases"] = prof.get("phases", [])
    cfg["breakpoints_to_test"] = prof.get("breakpoints_to_test", [])
    cfg.setdefault("grib", {})["out_dir"] = paths["grib_dir"]
    cfg.setdefault("pairs", {})["out_dir"] = paths["pairs_dir"]
    return cfg


# --------------------------------------------------------------------------- GRIB archive
def grib_key(prof: dict, init: datetime, lead_h: int, kind: str) -> str:
    """Archive key of the GRIB file of `kind` ('plev' or 'sfc') for this cycle and lead."""
    g = prof["grib"]
    return g["key_template"].format(init=init, lead=int(lead_h), product=g["products"][kind])


def grib_url(prof: dict, init: datetime, lead_h: int, kind: str) -> str:
    return f"{prof['grib']['base_url'].rstrip('/')}/{grib_key(prof, init, lead_h, kind)}"


def has_plev_output(prof: dict, init_hour: int, lead_h: int) -> bool:
    """True if the cycle starting at init_hour writes 3-D (plev) output out to lead_h (profile grib.cycles)."""
    for c in prof["grib"]["cycles"]:
        hours = range(24) if c["hours"] == "all" else c["hours"]
        if init_hour in hours and lead_h <= int(c["max_lead_h"]):
            return True
    return False


def bufkit_tar_url(prof: dict, cycle: datetime) -> str:
    b = prof["bufkit"]
    return f"{b['base_url'].rstrip('/')}/{b['tar_template'].format(c=cycle)}"


# --------------------------------------------------------------------------- grid
def grid_mismatches(prof: dict, p: dict, tol_deg: float = 1e-3, tol_m: float = 1.0) -> list[str]:
    """Differences between the profile's expected grid and GRIB section-3 parameters p (lcc_grid.grid_params_from_gid).
    Only Lambert conformal is implemented (GRIB2 template 3.30); another projection needs code in lcc_grid.py."""
    g = prof["grid"]
    if g["type"] != "lambert_conformal":
        return [f"grid type {g['type']} not implemented (only lambert_conformal)"]
    lon = lambda x: ((x + 180) % 360) - 180
    checks = [("nx", g["nx"], p["Ni"], 0), ("ny", g["ny"], p["Nj"], 0), ("dx_m", g["dx_m"], p["dx"], tol_m),
              ("lad", g["lad"], p["lad"], tol_deg), ("latin1", g["latin1"], p["latin1"], tol_deg),
              ("latin2", g["latin2"], p["latin2"], tol_deg), ("lov", lon(g["lov"]), lon(p["lov"]), tol_deg),
              ("la1", g["la1"], p["la1"], tol_deg), ("lo1", lon(g["lo1"]), lon(p["lo1"]), tol_deg)]
    return [f"{k}: profile {a} vs file {b}" for k, a, b, tol in checks if abs(float(a) - float(b)) > tol]
