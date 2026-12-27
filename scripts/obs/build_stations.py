#!/usr/bin/env python
"""Build/verify config/stations.csv (CONUS RAOB sites archived at UWyo).

Steps
 1. Candidate list = seed list (scripts/obs/station_seed.csv) + any station found by UWyo's
    /cgi-bin/sounding_json map listing at several sample times inside the CONUS box.
 2. For each candidate: fetch the UWyo INVENTORY for every year in the analysis period and count
    launches inside the period (all hours).
 3. Fetch the most recent launch CSV to take the launch-site lat/lon/elev from the first data row.
 4. Keep only sites inside the lower-48 box (CONUS_BOX; D-101). The list is shared by every model, so it does
    not depend on a model grid: each model's own station lookups drop sites outside its domain
    (grib/build_grid_lookup.py in_domain; bufkit station map 'poor' > 30 km; D-016).
    verified = >=1 launch in the period with a parsable CSV.

Re-run any time: python scripts/obs/build_stations.py [--workers 3]
Writes config/stations.csv and touches config/stations.READY. Detailed per-site inventory counts go to
data/processed/obs/station_inventory.csv.
"""
from __future__ import annotations

import argparse
import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, period, project_path  # noqa: E402
from scripts.common.uwyo import UWyoClient, is_csv_sounding, load_inventory  # noqa: E402
from datetime import timedelta  # noqa: E402

SEED = Path(__file__).with_name("station_seed.csv")
CONUS_BOX = (24.0, 50.0, -125.5, -66.5)  # lat_min, lat_max, lon_min, lon_max
DISCOVERY_EXTRA = ["2026-11-25 18:00:00", "2026-10-08 18:00:00", "2026-11-02 21:00:00"]  # known special-launch times


def read_seed(stations_csv: Path):
    """Seed list plus every station already in stations.csv (so discoveries persist between runs)."""
    with open(SEED) as f:
        seed = {r["wmo"]: dict(r) for r in csv.DictReader(f)}
    if stations_csv.exists():
        with open(stations_csv) as f:
            for r in csv.DictReader(f):
                c = seed.setdefault(r["wmo"], {"wmo": r["wmo"], "notes": ""})
                for k in ("icao", "name", "lat", "lon", "elev_m"):
                    if r.get(k) and not c.get(k):
                        c[k] = r[k]
                c["prelim_verified"] = r.get("verified", "")
                if "discovered" in r.get("notes", "") and not c.get("notes"):
                    c["notes"] = "discovered via sounding_json"
    return seed


def discovery_times(start, end):
    """Every 10 days across the period, alternating 00/12Z, plus two common special hours."""
    out, t, k = [], start.replace(hour=0, minute=0, second=0, tzinfo=None), 0
    while t <= end.replace(tzinfo=None):
        out.append(t + timedelta(hours=12 * (k % 2)))
        t += timedelta(days=10)
        k += 1
    out += [datetime.strptime(x, "%Y-%m-%d %H:%M:%S") for x in DISCOVERY_EXTRA]
    return out


def first_row(text):
    line = text.splitlines()[1].split(",")
    return float(line[2]), float(line[1]), float(line[4])  # lat, lon, height


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    cfg = load_config()
    start, end = period(cfg)
    cl = UWyoClient(pause_s=cfg["obs"].get("request_pause_s", 1.0))

    seed = read_seed(project_path(cfg["stations_file"]))
    cands = dict(seed)
    # --- discovery via map listing
    for t in discovery_times(start, end):
        try:
            listing = cl.stations_at(t)
        except Exception as e:  # noqa: BLE001
            print(f"listing failed {t}: {e!r}", flush=True)
            continue
        for s in listing:
            sid = str(s.get("stationid", ""))
            lat, lon = s.get("lat"), s.get("lon")
            if not sid.isdigit() or lat is None or sid[:2] not in ("72", "74"):  # US blocks only (D-101)
                continue
            if CONUS_BOX[0] <= lat <= CONUS_BOX[1] and CONUS_BOX[2] <= lon <= CONUS_BOX[3]:
                nm = s.get("name", "")
                if sid not in cands:
                    print(f"discovered {sid} {nm} {lat} {lon}", flush=True)
                    cands[sid] = {"icao": "", "wmo": sid, "name": nm, "notes": "discovered via sounding_json"}
                elif not cands[sid].get("name"):
                    cands[sid]["name"] = nm

    years = range(start.year, end.year + 1)
    s0, e0 = start.replace(tzinfo=None), end.replace(tzinfo=None)

    raw_dir = project_path(cfg["obs"].get("raw_dir", "data/raw/obs"))
    inv_dir = raw_dir / "_inventory"
    refresh_after = datetime.utcnow() - timedelta(hours=cfg["obs"].get("fetch", {}).get("inventory_max_age_h", 12))

    def check(wmo):
        rec = {"wmo": wmo, "n_period": 0, "n_00": 0, "n_12": 0, "n_special": 0, "first": None, "last": None,
               "last_any": None, "uwyo_name": "", "lat": None, "lon": None, "elev": None, "error": ""}
        try:
            inv = []
            for y in years:
                inv += load_inventory(cl, wmo, y, inv_dir, refresh_after)
                cache = inv_dir / f"{wmo}_{y}.json"
                if cache.exists() and not rec["uwyo_name"]:
                    import json
                    rec["uwyo_name"] = json.loads(cache.read_text()).get("name", "")
            inper = [(d, s) for d, s in inv if s0 <= d <= e0]
            rec.update(n_period=len(inper), n_00=sum(d.hour == 0 for d, _ in inper),
                       n_12=sum(d.hour == 12 for d, _ in inper),
                       n_special=sum(d.hour not in (0, 12) for d, _ in inper),
                       first=min((d for d, _ in inper), default=None), last=max((d for d, _ in inper), default=None),
                       last_any=max((d for d, _ in inv), default=None))
            # coordinates: newest local raw CSV if any, else fetch the newest synoptic launch
            local = sorted((raw_dir / wmo).glob("*.csv")) if (raw_dir / wmo).exists() else []
            if local:
                rec["lat"], rec["lon"], rec["elev"] = first_row(local[-1].read_text(errors="ignore"))
            else:
                syn = [(d, s) for d, s in inper if d.hour in (0, 12)] or inper
                for d, s in sorted(syn, reverse=True)[:2]:
                    st, txt = cl.sounding_csv(wmo, d, s)
                    if st == 200 and is_csv_sounding(txt):
                        rec["lat"], rec["lon"], rec["elev"] = first_row(txt)
                        break
        except Exception as e:  # noqa: BLE001
            rec["error"] = repr(e)[:150]
        print(wmo, rec["n_period"], rec["n_00"], rec["n_12"], rec["n_special"], rec["last"], rec["error"], flush=True)
        return rec

    with ThreadPoolExecutor(args.workers) as ex:
        recs = list(ex.map(check, sorted(cands)))

    inv_path = project_path("data/processed/obs/station_inventory.csv")
    inv_path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(inv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["wmo", "icao", "n_period", "n_00", "n_12", "n_special", "first", "last", "last_any"])
        for r in recs:
            c = cands[r["wmo"]]
            w.writerow([r["wmo"], c.get("icao", ""), r["n_period"], r["n_00"], r["n_12"], r["n_special"],
                        r["first"], r["last"], r["last_any"]])
            lat = r["lat"] if r["lat"] is not None else (float(c["lat"]) if c.get("lat") else None)
            lon = r["lon"] if r["lon"] is not None else (float(c["lon"]) if c.get("lon") else None)
            elev = r["elev"] if r["elev"] is not None else (float(c["elev_m"]) if c.get("elev_m") else None)
            if lat is None:
                print(f"skip {r['wmo']}: no coordinates and no data", flush=True)
                continue
            if not (CONUS_BOX[0] <= lat <= CONUS_BOX[1] and CONUS_BOX[2] <= lon <= CONUS_BOX[3]):
                print(f"skip {r['wmo']}: outside the CONUS box", flush=True)
                continue
            verified = r["n_period"] > 0 and r["lat"] is not None
            if r["error"]:
                verified = str(c.get("prelim_verified", "")).lower() == "true"
            notes = [c.get("notes", "")] if c.get("notes") else []
            if r["error"]:
                notes.append("UWyo check failed this run; status carried over from previous stations.csv")
            notes.append(f"{r['n_period']} launches in period ({r['n_00']}x00Z {r['n_12']}x12Z "
                         f"{r['n_special']}x other); last {r['last'] or r['last_any']}")
            if r["n_period"] and (r["n_00"] + r["n_12"]) < 0.25 * 2 * max((e0 - s0).days, 1):
                notes.append("irregular/non-routine launch site")
            rows.append({"icao": c.get("icao", ""), "wmo": r["wmo"], "name": r["uwyo_name"] or c.get("name", ""),
                         "lat": round(lat, 4), "lon": round(lon, 4), "elev_m": round(elev or 0),
                         "verified": verified, "notes": "; ".join(n for n in notes if n)})
    rows.sort(key=lambda r: (not r["verified"], r["icao"] or "ZZZ", r["wmo"]))
    out = project_path(cfg["stations_file"])
    tmp = out.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["icao", "wmo", "name", "lat", "lon", "elev_m", "verified", "notes"])
        w.writeheader()
        w.writerows(rows)
    tmp.replace(out)
    out.with_suffix(".READY").touch()
    print(f"wrote {out}: {sum(r['verified'] for r in rows)} verified / {len(rows)} total")


if __name__ == "__main__":
    main()
