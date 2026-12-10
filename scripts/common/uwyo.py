"""University of Wyoming upper-air (wsgi) client: throttled, retrying, thread-safe.

Endpoints used (discovered 2026-12-07, see logbook D-102):
  /wsgi/sounding?datetime=YYYY-mm-dd HH:MM:SS&id=WMO&type=TEXT:CSV   -> high-res CSV profile
  /wsgi/sounding?datetime=YYYY-01-01 00:00:00&id=WMO&type=INVENTORY  -> HTML calendar of every launch in that year
  /cgi-bin/sounding_json?datetime=YYYY-mm-dd HH:MM:SS                -> JSON list of stations with data at that time
"""
from __future__ import annotations

import json
import re
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

BASE = "https://weather.uwyo.edu"
UA = "sounding-verif-research/1.0 (python-requests; polite, throttled)"


class UWyoClient:
    def __init__(self, pause_s: float = 1.0, timeout_s: float = 90.0, max_retries: int = 5,
                 backoff_s: float = 5.0):
        self.pause_s = pause_s
        self.timeout_s = timeout_s
        self.max_retries = max_retries
        self.backoff_s = backoff_s
        self._lock = threading.Lock()
        self._next_ok = 0.0
        self._local = threading.local()

    def _session(self) -> requests.Session:
        s = getattr(self._local, "s", None)
        if s is None:
            s = requests.Session()
            s.headers["User-Agent"] = UA
            self._local.s = s
        return s

    def _throttle(self):
        # global (cross-thread) minimum spacing between request starts
        with self._lock:
            now = time.monotonic()
            wait = self._next_ok - now
            self._next_ok = max(now, self._next_ok) + self.pause_s
        if wait > 0:
            time.sleep(wait)

    def get(self, path: str, params: dict) -> tuple[int, str]:
        """GET with retries. Returns (status, text). Raises after max_retries on network/5xx/429."""
        last = None
        for attempt in range(self.max_retries):
            self._throttle()
            try:
                r = self._session().get(BASE + path, params=params, timeout=self.timeout_s)
                if r.status_code in (429, 500, 502, 503, 504):
                    last = f"HTTP {r.status_code}"
                    ra = r.headers.get("Retry-After")
                    delay = float(ra) if ra and ra.isdigit() else self.backoff_s * 2 ** attempt
                    time.sleep(min(delay, 300))
                    continue
                return r.status_code, r.text
            except requests.RequestException as e:
                last = repr(e)
                time.sleep(min(self.backoff_s * 2 ** attempt, 300))
        raise RuntimeError(f"UWyo request failed after {self.max_retries} tries: {path} {params}: {last}")

    # --- endpoints -------------------------------------------------------
    def sounding_csv(self, wmo: str, dt: datetime, src: str | None = None) -> tuple[int, str]:
        p = {"datetime": dt.strftime("%Y-%m-%d %H:%M:%S"), "id": wmo, "type": "TEXT:CSV"}
        if src:
            p["src"] = src
        return self.get("/wsgi/sounding", p)

    def inventory(self, wmo: str, year: int) -> list[tuple[datetime, str]]:
        """All launch times listed by UWyo for station/year -> [(datetime, src)]."""
        return self.inventory_full(wmo, year)[0]

    def inventory_full(self, wmo: str, year: int) -> tuple[list[tuple[datetime, str]], str]:
        """(launch list, station name) from the INVENTORY page."""
        st, txt = self.get("/wsgi/sounding", {"datetime": f"{year}-01-01 00:00:00", "id": wmo,
                                              "type": "INVENTORY"})
        if st != 200:
            return [], ""
        m = re.search(r"Inventory of Station.*?</H3>\s*<H3>(.*?)</H3>", txt, re.S)
        name = m.group(1).strip() if m else ""
        out = []
        for src, d in re.findall(r"src=([A-Za-z0-9]+)&(?:amp;)?datetime=(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)", txt):
            out.append((datetime.strptime(d, "%Y-%m-%d %H:%M:%S"), src))
        return sorted(set(out)), name

    def stations_at(self, dt: datetime) -> list[dict]:
        st, txt = self.get("/cgi-bin/sounding_json", {"datetime": dt.strftime("%Y-%m-%d %H:%M:%S")})
        if st != 200:
            return []
        try:
            return json.loads(txt).get("stations", [])
        except json.JSONDecodeError:
            return []


def is_csv_sounding(text: str) -> bool:
    return text.startswith("time,") and text.count("\n") > 2


def load_inventory(cl: UWyoClient, wmo: str, year: int, cache_dir: Path, refresh_after: datetime,
                   force=False) -> list[tuple[datetime, str]]:
    """Cached inventory. Re-fetched if it was fetched before `refresh_after` (i.e. could be stale)."""
    p = cache_dir / f"{wmo}_{year}.json"
    if p.exists() and not force:
        d = json.loads(p.read_text())
        if datetime.fromisoformat(d["fetched"]) >= refresh_after:
            return [(datetime.fromisoformat(t), s) for t, s in d["launches"]]
    inv, name = cl.inventory_full(wmo, year)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"wmo": wmo, "year": year, "name": name, "fetched": datetime.now(timezone.utc).replace(tzinfo=None).isoformat(),
                             "launches": [(t.isoformat(), s) for t, s in inv]}))
    return inv
