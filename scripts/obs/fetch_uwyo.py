#!/usr/bin/env python
"""Download UWyo high-resolution (TEXT:CSV) soundings for every station and launch in the period.

What gets requested (logbook D-102, D-103):
  * The UWyo per-station yearly INVENTORY page lists every archived launch (00/12Z and any
    non-routine hour). It is the authority on what exists, so specials (18Z, 21Z, ...) are found
    without brute-forcing hours.
  * Every inventory launch inside [period.start, period.end] is downloaded.
  * Synoptic slots (obs.synoptic_hours) NOT in the inventory are recorded in the manifest as
    status=not_in_inventory without a request (once the inventory is older than the slot by
    obs.fetch.settle_days, they are treated as confirmed missing).

Idempotent: existing CSVs are skipped; data/raw/obs/manifest.csv records every attempt
(ok / empty / error / not_in_inventory). Re-runs retry only `error`, and `empty` results that were
fetched within settle_days of the nominal time (late-arriving data).

Usage:
  python scripts/obs/fetch_uwyo.py                 # whole period, verified stations
  python scripts/obs/fetch_uwyo.py --start 2026-12-01 --end 2026-12-03 --stations 72357,72249
  python scripts/obs/fetch_uwyo.py --dry-run       # show what would be requested
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, parse_utc, period, project_path  # noqa: E402
from scripts.common.uwyo import UWyoClient, is_csv_sounding, load_inventory  # noqa: E402

MANIFEST_COLS = ["wmo", "nominal_time", "status", "http", "nbytes", "n_rows", "first_obs_time",
                 "src", "attempted_at", "note"]
log = logging.getLogger("fetch_uwyo")


def utcnow():
    return datetime.now(timezone.utc).replace(tzinfo=None)


class Manifest:
    def __init__(self, path: Path):
        self.path = path
        self.lock = threading.Lock()
        self.latest: dict[tuple[str, str], dict] = {}
        if path.exists():
            with open(path) as f:
                for r in csv.DictReader(f):
                    self.latest[(r["wmo"], r["nominal_time"])] = r
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            with open(path, "w", newline="") as f:
                csv.writer(f).writerow(MANIFEST_COLS)

    def add(self, rec: dict):
        with self.lock:
            with open(self.path, "a", newline="") as f:
                csv.DictWriter(f, fieldnames=MANIFEST_COLS).writerow({k: rec.get(k, "") for k in MANIFEST_COLS})
            self.latest[(rec["wmo"], rec["nominal_time"])] = rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start"), ap.add_argument("--end")
    ap.add_argument("--stations", help="comma list of WMO ids (default: verified stations in stations.csv)")
    ap.add_argument("--workers", type=int)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--refresh-inventory", action="store_true", help="re-fetch all inventories")
    ap.add_argument("--retry-empty", action="store_true", help="re-request every `empty` slot")
    args = ap.parse_args()

    cfg = load_config()
    oc = cfg["obs"]
    fc = oc.get("fetch", {})
    raw_dir = project_path(oc.get("raw_dir", "data/raw/obs"))
    logdir = project_path("logs")
    logdir.mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.StreamHandler(),
                                  logging.FileHandler(logdir / "fetch_uwyo.log")])

    start, end = period(cfg)
    if args.start:
        start = parse_utc(args.start)
    if args.end:
        end = parse_utc(args.end)
    s0, e0 = start.replace(tzinfo=None), end.replace(tzinfo=None)
    settle = timedelta(days=fc.get("settle_days", 3))

    st = pd.read_csv(project_path(cfg["stations_file"]), dtype={"wmo": str})
    if args.stations:
        wmos = args.stations.split(",")
    else:
        wmos = st.loc[st["verified"].astype(str).str.lower() == "true", "wmo"].tolist()
    workers = min(args.workers or fc.get("workers", 3), 4)
    cl = UWyoClient(pause_s=oc.get("request_pause_s", 1.0), timeout_s=fc.get("timeout_s", 120),
                    max_retries=fc.get("max_retries", 5), backoff_s=fc.get("backoff_s", 10))
    man = Manifest(raw_dir / "manifest.csv")
    now = utcnow()

    # ---- 1. inventories
    inv_dir = raw_dir / "_inventory"
    targets = []  # (time, wmo, src)
    n_noinv = 0
    for wmo in wmos:
        launches = []
        try:
            for y in range(s0.year, e0.year + 1):
                # inventory is final once fetched after (end of window or year) + settle; else refresh if stale
                final_after = min(datetime(y, 12, 31, 23), e0) + settle
                refresh_after = min(final_after, now - timedelta(hours=fc.get("inventory_max_age_h", 12)))
                launches += load_inventory(cl, wmo, y, inv_dir, refresh_after, force=args.refresh_inventory)
        except Exception as e:  # noqa: BLE001
            log.warning("inventory failed for %s (%r); skipping station this run", wmo, e)
            continue
        inset = {t for t, _ in launches}
        for t, src in launches:
            if s0 <= t <= e0:
                targets.append((t, wmo, src))
        # synoptic slots absent from the inventory -> record, no request
        t = s0.replace(minute=0, second=0)
        while t <= e0:
            if t.hour in oc["synoptic_hours"] and t not in inset:
                key = (wmo, t.strftime("%Y%m%d%H"))
                prev = man.latest.get(key)
                if prev is None or prev["status"] != "not_in_inventory" and prev["status"] != "ok":
                    if not args.dry_run:
                        man.add({"wmo": wmo, "nominal_time": key[1], "status": "not_in_inventory",
                                 "attempted_at": now.isoformat(timespec="seconds"),
                                 "note": "final" if now - t > settle else "provisional"})
                    n_noinv += 1
            t += timedelta(hours=1)
    log.info("inventory: %d stations, %d listed launches in %s..%s; %d synoptic slots not in inventory",
             len(wmos), len(targets), s0, e0, n_noinv)

    # ---- 2. decide what to request
    todo = []
    for t, wmo, src in sorted(targets):
        key = (wmo, t.strftime("%Y%m%d%H"))
        path = raw_dir / wmo / f"{key[1]}.csv"
        if path.exists() and path.stat().st_size > 0:
            continue
        prev = man.latest.get(key)
        if prev and prev["status"] == "empty" and not args.retry_empty:
            att = datetime.fromisoformat(prev["attempted_at"])
            if att - t > settle:
                continue  # confirmed missing
        todo.append((t, wmo, src, path))
    log.info("to request: %d (workers=%d, pause=%.2fs)", len(todo), workers, cl.pause_s)
    if args.dry_run:
        for x in todo[:20]:
            print(x[0], x[1], x[2])
        return

    # ---- 3. download
    done = {"ok": 0, "empty": 0, "error": 0}
    t_start = time.time()

    def work(item):
        t, wmo, src, path = item
        key = t.strftime("%Y%m%d%H")
        rec = {"wmo": wmo, "nominal_time": key, "src": src}
        try:
            code, txt = cl.sounding_csv(wmo, t, src)
            rec["http"] = code
            rec["nbytes"] = len(txt)
            if code == 200 and is_csv_sounding(txt):
                path.parent.mkdir(parents=True, exist_ok=True)
                tmp = path.with_suffix(".tmp")
                tmp.write_text(txt)
                tmp.replace(path)
                lines = txt.splitlines()
                rec.update(status="ok", n_rows=len(lines) - 1, first_obs_time=lines[1].split(",")[0])
            else:
                rec.update(status="empty", note=txt[:80].replace("\n", " ").replace(",", ";"))
        except Exception as e:  # noqa: BLE001
            rec.update(status="error", note=repr(e)[:200].replace(",", ";"))
        rec["attempted_at"] = utcnow().isoformat(timespec="seconds")
        man.add(rec)
        return rec

    with ThreadPoolExecutor(workers) as ex:
        futs = [ex.submit(work, it) for it in todo]
        for i, f in enumerate(as_completed(futs), 1):
            r = f.result()
            done[r["status"]] += 1
            if i % 25 == 0 or i == len(todo):
                el = time.time() - t_start
                eta = el / i * (len(todo) - i)
                log.info("%d/%d ok=%d empty=%d error=%d  elapsed=%.0fmin eta=%.0fmin  last=%s %s",
                         i, len(todo), done["ok"], done["empty"], done["error"], el / 60, eta / 60,
                         r["wmo"], r["nominal_time"])
    log.info("finished: %s", done)


if __name__ == "__main__":
    main()
