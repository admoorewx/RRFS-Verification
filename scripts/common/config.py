"""Shared config helpers: load config/config.yaml and resolve paths/periods."""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = PROJECT_ROOT / "config" / "config.yaml"


def load_config(path: str | Path | None = None) -> dict:
    with open(path or CONFIG_PATH) as f:
        return yaml.safe_load(f)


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
