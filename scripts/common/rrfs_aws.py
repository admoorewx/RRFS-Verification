"""Helpers for reading RRFS GRIB2 files on AWS (noaa-rrfs-ops-pds) by HTTP byte range.

Nothing here writes full GRIB files to disk: messages are fetched into memory and
decoded with ecCodes from the bytes.

Used by scripts/grib/*. See scripts/grib/README.md.
"""
from __future__ import annotations

import json
import os
import re
import struct
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timedelta

import numpy as np
import requests

BASE_URL = "https://noaa-rrfs-ops-pds.s3.amazonaws.com"

_session_local = None


def _session() -> requests.Session:
    # one Session per thread (requests.Session is not guaranteed thread-safe)
    import threading
    global _session_local
    if _session_local is None:
        _session_local = threading.local()
    s = getattr(_session_local, "s", None)
    if s is None:
        s = requests.Session()
        adapter = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
        s.mount("https://", adapter)
        _session_local.s = s
    return s


def http_get(url: str, byte_range: tuple[int, int] | None = None, retries: int = 5,
             timeout: float = 120.0) -> bytes | None:
    """GET a URL (optionally a closed byte range [a, b]). Returns None on 404."""
    headers = {}
    if byte_range is not None:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[1]}"
    delay = 2.0
    for attempt in range(retries):
        try:
            r = _session().get(url, headers=headers, timeout=timeout)
            if r.status_code == 404:
                return None
            if r.status_code in (200, 206):
                data = r.content
                if byte_range is not None:
                    want = byte_range[1] - byte_range[0] + 1
                    if len(data) != want:
                        raise IOError(f"short read {len(data)} != {want}")
                return data
            if r.status_code in (403,) and attempt == 0:
                # S3 returns 403 for missing keys when listing is denied; treat as missing
                return None
            raise IOError(f"HTTP {r.status_code}")
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(delay)
            delay *= 2
    return None


def http_size(url: str) -> int | None:
    r = _session().head(url, timeout=60)
    if r.status_code != 200:
        return None
    return int(r.headers["Content-Length"])


def list_keys(prefix: str, base_url: str = BASE_URL) -> dict[str, int]:
    """List S3 keys under prefix -> {key: size}. Anonymous ListObjectsV2."""
    out: dict[str, int] = {}
    token = None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        for attempt in range(5):
            try:
                r = _session().get(base_url + "/", params=params, timeout=60)
                r.raise_for_status()
                break
            except Exception:
                if attempt == 4:
                    raise
                time.sleep(2 ** attempt)
        txt = r.text
        for k, s in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", txt, flags=re.S):
            out[k] = int(s)
        m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", txt)
        if not m:
            break
        token = m.group(1)
    return out


# --------------------------------------------------------------------------- keys
def rrfs_key(init: datetime, lead_h: int, product: str, domain: str = "conus",
             res: str = "3km") -> str:
    """product: 'prslev' or '2dfld'."""
    return (f"rrfs.{init:%Y%m%d}/{init:%H}/rrfs.t{init:%H}z.{product}.{res}."
            f"f{lead_h:03d}.{domain}.grib2")


# --------------------------------------------------------------------------- index
@dataclass
class Msg:
    num: int
    start: int
    end: int          # inclusive
    var: str
    level: str
    ftime: str

    @property
    def size(self) -> int:
        return self.end - self.start + 1


def parse_idx(text: str, file_size: int) -> list[Msg]:
    rows = []
    for line in text.strip().splitlines():
        p = line.split(":")
        rows.append((int(p[0]), int(p[1]), p[3], p[4], p[5]))
    msgs = []
    for k, (n, off, var, lev, ft) in enumerate(rows):
        end = (rows[k + 1][1] - 1) if k + 1 < len(rows) else file_size - 1
        msgs.append(Msg(n, off, end, var, lev, ft))
    return msgs


# Minimal GRIB2 section-4 decoder used to build an index when the .idx sidecar is
# missing (seen sporadically in Aug 2026, e.g. rrfs.20260813/00 2dfld f012).
_PARAM = {  # (discipline, category, number) -> wgrib2 name
    (0, 0, 0): "TMP", (0, 0, 6): "DPT", (0, 1, 0): "SPFH", (0, 1, 1): "RH",
    (0, 1, 3): "PWAT", (0, 1, 7): "PRATE", (0, 1, 8): "APCP", (0, 2, 2): "UGRD",
    (0, 2, 3): "VGRD", (0, 3, 0): "PRES", (0, 3, 5): "HGT", (0, 3, 196): "HPBL", (0, 3, 18): "HPBL",
    (0, 7, 6): "CAPE", (0, 7, 7): "CIN", (0, 16, 196): "REFC", (0, 16, 195): "REFD",
    (0, 16, 5): "REFC", (0, 16, 4): "REFD", (0, 16, 3): "RETOP",
    (0, 16, 198): "MAXREF", (0, 3, 1): "PRMSL", (0, 3, 192): "MSLET",
}


def _level_str(t1, v1, t2, v2) -> str:
    if t1 == 1:
        return "surface"
    if t1 == 10:
        return "entire atmosphere (considered as a single layer)" if t2 == 255 else "entire atmosphere"
    if t1 == 100:
        return f"{v1/100:g} mb"
    if t1 == 103:
        return f"{v1:g} m above ground"
    if t1 == 108:
        return f"{v1/100:g}-{v2/100:g} mb above ground"
    if t1 == 200:
        return "entire atmosphere (considered as a single layer)"
    return f"lev{t1}:{v1:g}"


def _scaled(scale: int, val: int) -> float:
    if val in (0xFFFFFFFF,) or scale == 255:
        return float("nan")
    if scale > 127:
        scale = -(scale - 128)
    return val / (10.0 ** scale)


def scan_index(url: str, file_size: int, stop_after: int | None = None,
               head_bytes: int = 600) -> list[Msg]:
    """Build a wgrib2-style inventory by walking GRIB2 message headers with range reads."""
    msgs: list[Msg] = []
    off = 0
    n = 0
    while off < file_size:
        n += 1
        hb = http_get(url, (off, min(off + head_bytes, file_size) - 1))
        assert hb[:4] == b"GRIB", f"bad GRIB magic at {off}"
        disc = hb[6]
        total = struct.unpack(">Q", hb[8:16])[0]
        # walk sections 1.. until section 4
        p = 16
        var, level, ftime = "UNK", "UNK", "UNK"
        while p + 5 <= len(hb):
            slen = struct.unpack(">I", hb[p:p + 4])[0]
            snum = hb[p + 4]
            if snum == 4:
                s4 = hb[p:p + slen]
                tmpl = struct.unpack(">H", s4[7:9])[0]
                cat, num = s4[9], s4[10]
                fct = struct.unpack(">I", s4[18:22])[0]
                t1, sc1, v1 = s4[22], s4[23], struct.unpack(">I", s4[24:28])[0]
                t2, sc2, v2 = s4[28], s4[29], struct.unpack(">I", s4[30:34])[0]
                var = _PARAM.get((disc, cat, num), f"d{disc}c{cat}n{num}")
                level = _level_str(t1, _scaled(sc1, v1), t2, _scaled(sc2, v2))
                if tmpl == 8 and len(s4) >= 53:
                    stat = s4[46]
                    length = struct.unpack(">I", s4[49:53])[0]
                    kind = {0: "ave", 1: "acc", 2: "max", 3: "min"}.get(stat, f"stat{stat}")
                    ftime = f"{fct}-{fct+length} hour {kind} fcst"
                else:
                    ftime = f"{fct} hour fcst"
                break
            if slen == 0:
                break
            p += slen
        msgs.append(Msg(n, off, off + total - 1, var, level, ftime))
        off += total
        if stop_after is not None and n >= stop_after:
            break
    return msgs


def get_index(url: str, cache_dir: str | None = None, stop_after: int | None = None
              ) -> tuple[list[Msg], str] | None:
    """Return (messages, how) where how is 'idx' or 'scan'. None if GRIB file missing."""
    size = http_size(url)
    if size is None:
        return None
    txt = http_get(url + ".idx")
    if txt is not None:
        return parse_idx(txt.decode(), size), "idx"
    cache = None
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
        cache = os.path.join(cache_dir, url.split("/")[-3] + "_" + url.split("/")[-2] + "_" + url.split("/")[-1] + ".json")
        if os.path.exists(cache):
            with open(cache) as f:
                return [Msg(**d) for d in json.load(f)], "scan"
    msgs = scan_index(url, size, stop_after=stop_after)
    if cache:
        with open(cache, "w") as f:
            json.dump([m.__dict__ for m in msgs], f)
    return msgs, "scan"


# --------------------------------------------------------------------------- fetch
def fetch_messages(url: str, msgs: list[Msg], workers: int = 6, max_gap: int = 200_000,
                   max_chunk: int = 40_000_000) -> dict[int, bytes]:
    """Fetch the listed messages with concurrent range GETs. Adjacent messages
    (gap <= max_gap bytes) are merged into a single request. Returns {num: bytes}."""
    msgs = sorted(msgs, key=lambda m: m.start)
    groups: list[list[Msg]] = []
    for m in msgs:
        if groups and m.start - groups[-1][-1].end - 1 <= max_gap and \
                m.end - groups[-1][0].start < max_chunk:
            groups[-1].append(m)
        else:
            groups.append([m])

    def _get(g):
        a, b = g[0].start, g[-1].end
        data = http_get(url, (a, b))
        return {m.num: data[m.start - a:m.end - a + 1] for m in g}

    out: dict[int, bytes] = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for d in ex.map(_get, groups):
            out.update(d)
    return out


def decode(msg_bytes: bytes) -> tuple[np.ndarray, dict]:
    """Decode one GRIB2 message to a (Nj, Ni) float32 array (j=0 is south row)."""
    import eccodes
    gid = eccodes.codes_new_from_message(msg_bytes)
    try:
        ni = eccodes.codes_get(gid, "Ni")
        nj = eccodes.codes_get(gid, "Nj")
        vals = eccodes.codes_get_values(gid).astype(np.float32)
        miss = eccodes.codes_get(gid, "missingValue")
        if eccodes.codes_get(gid, "bitmapPresent"):
            vals[vals == miss] = np.nan
        meta = {
            "uvRelativeToGrid": eccodes.codes_get(gid, "uvRelativeToGrid"),
            "resolutionAndComponentFlags": eccodes.codes_get(gid, "resolutionAndComponentFlags"),
            "shortName": eccodes.codes_get(gid, "shortName"),
        }
        assert eccodes.codes_get(gid, "jScansPositively") == 1
        assert eccodes.codes_get(gid, "iScansNegatively") == 0
        assert eccodes.codes_get(gid, "jPointsAreConsecutive") == 0
    finally:
        eccodes.codes_release(gid)
    return vals.reshape(nj, ni), meta
