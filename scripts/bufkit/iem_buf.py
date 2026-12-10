"""Fetch and parse IEM BUFKIT text files (<prefix>_{sid}.buf; RRFS: rrfs_{sid}.buf) into the same schema as decode_aws.py.

Used for cross-validation of the AWS BUFR decoder (D-200).  IEM file name = lower-case BUFR RPID
(e.g. 723570 'OUN' -> rrfs_oun.buf; 725620 'KLBF' -> rrfs_klbf.buf).

  python scripts/bufkit/iem_buf.py --cycle 2026120100 --sids oun klbf

Raw files: <bufkit_raw_dir>/iem/YYYYMMDDHH/<prefix>_{sid}.buf (prefix = profile bufkit.iem_file_prefix)
"""
from __future__ import annotations

import argparse
import re
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.config import load_config, mpath  # noqa: E402

IEM_DIR = mpath("bufkit_raw_dir") / "iem"
MISSING = -9999.0


def fetch(cycle: str, sid: str, cfg: dict | None = None) -> Path | None:
    cfg = cfg or load_config()
    out = IEM_DIR / cycle / f"{cfg['model']['bufkit']['iem_file_prefix']}_{sid}.buf"
    if out.exists() and out.stat().st_size > 0:
        return out
    c = datetime.strptime(cycle, "%Y%m%d%H")
    url = cfg["model"]["bufkit"]["iem_url_template"].format(Y=f"{c:%Y}", m=f"{c:%m}", d=f"{c:%d}", H=f"{c:%H}", sid=sid)
    r = requests.get(url, timeout=120)
    if r.status_code != 200:
        return None
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(r.content)
    return out


def parse(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (profiles, surface) DataFrames (surface = the STN YYMMDD... block, raw GEMPAK names)."""
    txt = Path(path).read_text()
    snparm = re.search(r"SNPARM\s*=\s*([^\n]+)", txt).group(1).strip().split(";")
    head, _, sfc_txt = txt.partition("\nSTN YYMMDD/HHMM")
    rows = []
    for blk in re.split(r"\n(?=STID = )", head)[1:]:
        m = re.search(r"STID = (\S*)\s+STNM = (\d+)\s+TIME = (\d{6})/(\d{4})", blk)
        sl = re.search(r"SLAT = ([-\d.]+)\s+SLON = ([-\d.]+)\s+SELV = ([-\d.]+)", blk)
        stim = int(re.search(r"STIM = (\d+)", blk).group(1))
        valid = datetime.strptime(m.group(3) + m.group(4), "%y%m%d%H%M")
        # data starts after the parameter-name lines (the last name line contains the final SNPARM name)
        lines = blk.splitlines()
        k = next(i for i, l in enumerate(lines) if l.strip().startswith(snparm[0] + " "))
        while snparm[-1] not in lines[k].split():
            k += 1
        vals = np.array(" ".join(lines[k + 1:]).split(), dtype="f8")
        vals = vals[: len(vals) // len(snparm) * len(snparm)].reshape(-1, len(snparm))
        d = pd.DataFrame(vals, columns=snparm).replace(MISSING, np.nan)
        d["stid"] = m.group(1)
        d["stnm"] = int(m.group(2))
        d["valid_time"] = pd.Timestamp(valid, tz="UTC")
        d["lead_h"] = stim
        d["model_lat"], d["model_lon"], d["model_elev_m"] = map(float, sl.groups())
        d["level"] = np.arange(1, len(d) + 1)
        rows.append(d)
    prof = pd.concat(rows, ignore_index=True)
    spd = prof["SKNT"] * 0.514444
    rad = np.radians(prof["DRCT"])
    prof = prof.rename(columns={"PRES": "pres_hpa", "TMPC": "temp_c", "DWPC": "dwpt_c", "HGHT": "hght_msl_m",
                                "OMEG": "omega_pas", "CFRL": "cfrl_pct"})
    prof["u_ms"] = -spd * np.sin(rad)
    prof["v_ms"] = -spd * np.cos(rad)
    prof["hght_agl_m"] = prof["hght_msl_m"] - prof["model_elev_m"]
    prof["source"] = "bufkit_iem"
    prof["point"] = "nearest"
    # surface block
    names = []
    lines = ("STN YYMMDD/HHMM" + sfc_txt).splitlines()
    i = 0
    while i < len(lines) and not re.match(r"^\d+ \d{6}/\d{4}", lines[i]):
        names += lines[i].split()
        i += 1
    toks = " ".join(lines[i:]).split()
    n = len(names)
    recs = [toks[j:j + n] for j in range(0, len(toks) - n + 1, n)]
    sfc = pd.DataFrame(recs, columns=names)
    for c in names[2:]:
        sfc[c] = pd.to_numeric(sfc[c]).replace(MISSING, np.nan)
    sfc["valid_time"] = pd.to_datetime(sfc["YYMMDD/HHMM"], format="%y%m%d/%H%M", utc=True)
    return prof, sfc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cycle", required=True)
    ap.add_argument("--sids", nargs="+", required=True)
    a = ap.parse_args()
    for s in a.sids:
        p = fetch(a.cycle, s)
        print(s, p)


if __name__ == "__main__":
    main()
