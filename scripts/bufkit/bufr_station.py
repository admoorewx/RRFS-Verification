"""Helpers shared by the BUFKIT stage: station catalog of the RRFS bufrsnd tarball and
RAOB -> BUFR-point mapping.

The RRFS BUFR sounding files are named ``bufr.SSSSSS.YYYYMMDDHH`` where SSSSSS is the 6-digit NCEP
station number (STNM).  For most RAOB sites STNM = WMO*10 (e.g. OUN 72357 -> 723570) but not always
(BNA has a dedicated point 072327; RIW/TFX/VEF/PSR/LMN have no WMO*10 entry).  The mapping is therefore
done by distance from the RAOB location to the BUFR header lat/lon, never by ID alone (see D-203).
"""
from __future__ import annotations

import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import ncepbufr_dx as nb  # noqa: E402
from common.config import project_path  # noqa: E402

STATION_MAP = project_path("config/bufkit_station_map.csv")
CATALOG_DIR = project_path("data/raw/bufkit/aws/catalog")


def member_id(name: str) -> str | None:
    base = name.rsplit("/", 1)[-1]
    p = base.split(".")
    if len(p) == 3 and p[0] == "bufr" and len(p[1]) == 6 and p[1].isdigit():
        return p[1]
    return None


def header_of(raw: bytes) -> dict:
    """Decode the header (HEADR) of the first data subset of a station file."""
    _, msgs = nb.read_file(raw, max_data_messages=1)
    m, subs = msgs[0]
    h = {k: v for k, v in subs[0] if not isinstance(v, list)}
    nlev = next(len(v) for k, v in subs[0] if k == "PROFILE")
    return dict(stnm=int(h["STNM"]), rpid=h["RPID"], clat=h["CLAT"], clon=h["CLON"], gelv=h["GELV"], nlev=nlev)


def catalog_from_tar(fileobj) -> pd.DataFrame:
    """Header catalog of every member of a bufrsnd tar (streamed)."""
    rows = []
    with tarfile.open(fileobj=fileobj, mode="r|*") as tf:
        for ti in tf:
            sid = member_id(ti.name)
            if sid is None or not ti.isfile():
                continue
            raw = tf.extractfile(ti).read()
            h = header_of(raw)
            h["fid"] = sid
            rows.append(h)
    return pd.DataFrame(rows)[["fid", "stnm", "rpid", "clat", "clon", "gelv", "nlev"]]


def haversine_km(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def build_station_map(stations: pd.DataFrame, catalog: pd.DataFrame, n_spares: int = 2,
                      spare_radius_km: float = 30.0, good_km: float = 10.0) -> pd.DataFrame:
    """One row per (RAOB, BUFR point) pair: role='primary' (nearest BUFR point) or 'spare'."""
    rows = []
    cat = catalog.reset_index(drop=True)
    for _, s in stations.iterrows():
        if pd.isna(s.lat) or pd.isna(s.lon):
            continue
        d = haversine_km(s.lat, s.lon, cat.clat.values, cat.clon.values)
        order = np.argsort(d)
        wmo0 = f"{int(s.wmo)}0"
        for rank, i in enumerate(order[: 1 + n_spares]):
            if rank > 0 and d[i] > spare_radius_km:
                break
            c = cat.iloc[i]
            dist = float(d[i])
            if rank == 0:
                q = "good" if dist <= good_km else ("fair" if dist <= spare_radius_km else "poor")
            else:
                q = ""
            rows.append(dict(icao=s.icao, wmo=int(s.wmo), raob_lat=s.lat, raob_lon=s.lon, raob_elev_m=s.elev_m,
                             bufr_id=c.fid, bufr_rpid=c.rpid, model_lat=c.clat, model_lon=c.clon,
                             model_elev_m=c.gelv, dist_km=round(dist, 2),
                             dz_m=(round(float(c.gelv - s.elev_m), 1) if pd.notna(s.elev_m) else np.nan),
                             role="primary" if rank == 0 else "spare", rank=rank,
                             id_is_wmo0=(c.fid == wmo0), map_quality=q))
    return pd.DataFrame(rows)


EXTRA_IDS = project_path("config/bufkit_extra_ids.csv")


def keep_ids(path: Path = STATION_MAP, extra: Path = EXTRA_IDS) -> set[str]:
    """BUFR ids to archive: every id in the station map (primaries + spares) plus the extra spares
    (nearest BUFR point to every other IGRA2 RAOB active since 2025 in the RRFS domain; D-204)."""
    ids = set(pd.read_csv(path, dtype={"bufr_id": str}).bufr_id)
    if Path(extra).exists():
        ids |= set(pd.read_csv(extra, dtype={"bufr_id": str}).bufr_id)
    return ids
