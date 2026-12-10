"""Archive the model's BUFR soundings from its archive (profile bufkit.base_url/tar_template; RRFS: AWS
noaa-rrfs-ops-pds) for our stations.

For every hourly cycle (oldest first) it streams the cycle tarball (RRFS: rrfs.tHHz.bufrsnd.tar.gz, ~116 MB) over HTTP,
keeps only the members in the keep set (the model station map + extra ids, profile paths.station_map / bufkit_extra_ids),
and writes them to

    data/raw/bufkit/aws/YYYYMMDDHH/bufrsnd_sel.tar.gz      (selected members, original names)
    data/raw/bufkit/aws/YYYYMMDDHH/_done.json              (kept ids, all ids in the source tarball, sizes)

The full tarball is never written to disk (streamed; equivalent to "delete after extraction").
Idempotent and resumable: a cycle with _done.json that already holds every wanted id is skipped.
If the keep set grows, cycles are re-fetched (only while AWS still has them).  Every attempt is
appended to data/raw/bufkit/aws/manifest.csv.

Usage:
  python scripts/bufkit/archive_aws.py [--start 2026081200] [--end 2026120700] [--workers 4]
                                       [--newest-first] [--dry-run]
Default start = config period.start, default end = now - 6 h (bufrsnd for long runs is posted a few
hours after init).  Only the 00/06/12/18Z cycles carry bufrsnd (verified for every cycle 2026-08-12 to
2026-12-07, D-201); use --all-hours to probe every hour anyway.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bufr_station import keep_ids, member_id  # noqa: E402
from common import model as M  # noqa: E402
from common.config import load_config, mpath, parse_utc  # noqa: E402

AWS_DIR = mpath("bufkit_raw_dir") / "aws"
MANIFEST = AWS_DIR / "manifest.csv"
MANIFEST_COLS = ["cycle", "status", "n_kept", "n_available", "bytes_saved", "src_bytes", "seconds", "utc", "note"]
SEL_NAME = "bufrsnd_sel.tar.gz"


def cycle_url(prof: dict, c: datetime) -> str:
    return M.bufkit_tar_url(prof, c)


def done_info(cdir: Path) -> dict | None:
    f = cdir / "_done.json"
    if f.exists():
        try:
            return json.loads(f.read_text())
        except Exception:
            return None
    return None


def needs_fetch(cdir: Path, want: set[str]) -> bool:
    info = done_info(cdir)
    if info is None or not (cdir / SEL_NAME).exists():
        return True
    avail = set(info.get("available", []))
    kept = set(info.get("kept", []))
    return bool((want & avail) - kept)


class _CountingReader(io.RawIOBase):
    def __init__(self, raw):
        self.raw = raw
        self.n = 0

    def readable(self):
        return True

    def readinto(self, b):
        data = self.raw.read(len(b))
        if not data:
            return 0
        n = len(data)
        b[:n] = data
        self.n += n
        return n


def fetch_cycle(prof: dict, c: datetime, want: set[str], retries: int = 4) -> dict:
    cdir = AWS_DIR / f"{c:%Y%m%d%H}"
    url = cycle_url(prof, c)
    t0 = time.time()
    last_err = ""
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=(30, 300)) as r:
                if r.status_code in (403, 404):
                    return dict(cycle=f"{c:%Y%m%d%H}", status="missing", note=f"HTTP {r.status_code}",
                                seconds=round(time.time() - t0, 1))
                r.raise_for_status()
                r.raw.decode_content = False
                cr = _CountingReader(r.raw)
                stream = io.BufferedReader(cr, buffer_size=1 << 20)
                avail, members = [], []
                with tarfile.open(fileobj=stream, mode="r|gz") as tf:
                    for ti in tf:
                        if not ti.isfile():
                            continue
                        sid = member_id(ti.name)
                        base_name = ti.name.rsplit("/", 1)[-1]
                        if sid is None:
                            if base_name == "bufrloc":
                                members.append((base_name, tf.extractfile(ti).read()))
                            continue
                        avail.append(sid)
                        if sid in want:
                            members.append((base_name, tf.extractfile(ti).read()))
            cdir.mkdir(parents=True, exist_ok=True)
            part = cdir / (SEL_NAME + ".part")
            with tarfile.open(part, "w:gz", compresslevel=6) as out:
                for name, data in members:
                    ti = tarfile.TarInfo(name)
                    ti.size = len(data)
                    ti.mtime = int(c.replace(tzinfo=timezone.utc).timestamp())
                    out.addfile(ti, io.BytesIO(data))
            os.replace(part, cdir / SEL_NAME)
            kept = sorted(member_id(n) for n, _ in members if member_id(n))
            info = dict(cycle=f"{c:%Y%m%d%H}", url=url, kept=kept, available=sorted(avail),
                        src_bytes=cr.n, saved_bytes=(cdir / SEL_NAME).stat().st_size,
                        utc=datetime.now(timezone.utc).isoformat(timespec="seconds"))
            (cdir / "_done.json.part").write_text(json.dumps(info))
            os.replace(cdir / "_done.json.part", cdir / "_done.json")
            missing_wanted = sorted(want - set(avail))
            return dict(cycle=info["cycle"], status="ok", n_kept=len(kept), n_available=len(avail),
                        bytes_saved=info["saved_bytes"], src_bytes=cr.n, seconds=round(time.time() - t0, 1),
                        note=(f"{len(missing_wanted)} wanted ids absent" if missing_wanted else ""))
        except Exception as e:  # network / truncated gzip -> retry the whole cycle
            last_err = f"{type(e).__name__}: {e}"[:200]
            time.sleep(5 * (attempt + 1))
    return dict(cycle=f"{c:%Y%m%d%H}", status="error", note=last_err, seconds=round(time.time() - t0, 1))


def append_manifest(row: dict):
    new = not MANIFEST.exists()
    row = {k: row.get(k, "") for k in MANIFEST_COLS}
    row["utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    with open(MANIFEST, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MANIFEST_COLS)
        if new:
            w.writeheader()
        w.writerow(row)


def main():
    cfg = load_config()
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default=None, help="YYYYMMDDHH (default: config period.start)")
    ap.add_argument("--end", default=None, help="YYYYMMDDHH (default: now - 6 h)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--newest-first", action="store_true")
    ap.add_argument("--all-hours", action="store_true",
                    help="try every hourly cycle (default: only the profile's bufkit.cycle_hours; for RRFS "
                         "00/06/12/18Z, since the hourly 18-h cycles have no bufrsnd, D-201)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    start = (datetime.strptime(args.start, "%Y%m%d%H") if args.start
             else parse_utc(cfg["period"]["start"]).replace(tzinfo=None))
    end = (datetime.strptime(args.end, "%Y%m%d%H") if args.end
           else (datetime.now(timezone.utc) - timedelta(hours=6)).replace(tzinfo=None, minute=0, second=0,
                                                                          microsecond=0))
    want = keep_ids()
    prof = cfg["model"]
    AWS_DIR.mkdir(parents=True, exist_ok=True)

    cycles = []
    c = start
    hours = set(range(24)) if args.all_hours else set(cfg["model"]["bufkit"]["cycle_hours"])
    while c <= end:
        if c.hour in hours and needs_fetch(AWS_DIR / f"{c:%Y%m%d%H}", want):
            cycles.append(c)
        c += timedelta(hours=1)
    if args.newest_first:
        cycles.reverse()
    print(f"{len(want)} ids wanted; {len(cycles)} cycles to fetch between {start:%Y%m%d%H} and {end:%Y%m%d%H}",
          flush=True)
    if args.dry_run:
        return
    n_ok = n_err = n_miss = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(fetch_cycle, prof, c, want): c for c in cycles}
        for i, f in enumerate(as_completed(futs), 1):
            row = f.result()
            append_manifest(row)
            n_ok += row["status"] == "ok"
            n_err += row["status"] == "error"
            n_miss += row["status"] == "missing"
            el = time.time() - t0
            eta = el / i * (len(cycles) - i)
            print(f"[{i}/{len(cycles)}] {row['cycle']} {row['status']} {row.get('n_kept', '')} "
                  f"{row.get('seconds', '')}s {row.get('note', '')} | ok={n_ok} miss={n_miss} err={n_err} "
                  f"ETA {eta / 3600:.2f} h", flush=True)
    print("done", dict(ok=n_ok, missing=n_miss, error=n_err))


if __name__ == "__main__":
    main()
