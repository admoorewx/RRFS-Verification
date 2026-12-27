"""Shared config helpers: load config/config.yaml merged with the active model profile; resolve paths/periods.

The model profile (config/models/<id>.yaml; config.yaml model_profile, or env VERIF_MODEL) is merged in by
common.model.apply_profile (D-016): cfg["model"] is the profile, cfg["paths"] the model's data/output locations.
"""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = PROJECT_ROOT / "config" / "config.yaml"


def load_config(path: str | Path | None = None, model: str | None = None) -> dict:
    """config.yaml plus the model profile (model: profile id; default env VERIF_MODEL, else model_profile)."""
    from . import model as M
    with open(path or CONFIG_PATH) as f:
        cfg = yaml.safe_load(f)
    return M.apply_profile(cfg, model)


_CFG_CACHE: dict = {}


def mpath(key: str, path: bool = True):
    """A location of the active model (profile paths, e.g. 'station_map', 'bufkit_cycles_dir') as an absolute Path
    (path=False: the raw string). Cached per model id; for module-level constants."""
    from . import model as M
    import os
    mid = os.environ.get("VERIF_MODEL") or "__default__"
    if mid not in _CFG_CACHE:
        _CFG_CACHE[mid] = load_config()
    v = _CFG_CACHE[mid]["paths"][key]
    return project_path(v) if path else v


def project_path(rel: str | Path) -> Path:
    p = Path(rel)
    return p if p.is_absolute() else PROJECT_ROOT / p


def parse_utc(s: str) -> datetime:
    s = s.replace("Z", "+00:00")
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def period(cfg: dict) -> tuple[datetime, datetime]:
    """Return (start, end) in UTC. end=null means yesterday 12Z-inclusive (now minus 1 day, end of day)."""
    start = parse_utc(cfg["period"]["start"])
    end_s = cfg["period"].get("end")
    if end_s:
        end = parse_utc(end_s)
    else:
        y = datetime.now(timezone.utc) - timedelta(days=1)
        end = y.replace(hour=23, minute=59, second=59, microsecond=0)
    return start, end
