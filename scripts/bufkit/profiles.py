"""Convert decoded model BUFR sounding subsets (NCEP format, e.g. RRFS) into tidy tables (one row per level / one row per hour).

Shared by decode_aws.py (AWS BUFR) and iem_buf.py (IEM text .buf) so both sources produce the same schema.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

RD = 287.04       # J kg-1 K-1
G = 9.80665       # m s-2
EPS = 0.622
T0 = 273.15       # K (BUFKIT/GEMPAK TMPC uses 273.15)

PROFILE_COLS = [
    "wmo", "icao", "bufr_id", "init_time", "valid_time", "lead_h", "source", "point",
    "model_lat", "model_lon", "model_elev_m", "level",
    "pres_hpa", "hght_msl_m", "hght_agl_m", "temp_c", "dwpt_c", "u_ms", "v_ms",
    "spfh_gkg", "omega_pas", "cwtr_gkg", "imxr_gkg", "cfrl_pct", "tke_m2s2", "dtcp_ks", "dtgp_ks",
]


def dewpoint_c(q_kgkg, p_hpa):
    """Dewpoint (C) from specific humidity and pressure, Bolton (1980) inversion over water."""
    q = np.clip(np.asarray(q_kgkg, dtype="f8"), 1e-10, None)
    e = q * p_hpa / (EPS + (1 - EPS) * q)
    lne = np.log(e / 6.112)
    return 243.5 * lne / (17.67 - lne)


def hypsometric_heights(p_hpa, t_k, q_kgkg, psfc_hpa, zsfc_m):
    """Heights (m MSL) of model mid-levels by integrating the hypsometric equation upward from the
    model surface (pressure psfc at model terrain height zsfc) with virtual temperature.
    Levels must be ordered bottom -> top.  The surface-to-level-1 layer uses Tv of level 1."""
    p = np.asarray(p_hpa, "f8")
    tv = np.asarray(t_k, "f8") * (1 + 0.6078 * np.asarray(q_kgkg, "f8"))
    z = np.empty_like(p)
    if not np.isfinite(psfc_hpa) or psfc_hpa <= p[0]:
        psfc_hpa = p[0]
    z[0] = zsfc_m + RD / G * tv[0] * np.log(psfc_hpa / p[0])
    tvm = 0.5 * (tv[1:] + tv[:-1])
    z[1:] = z[0] + np.cumsum(RD / G * tvm * np.log(p[:-1] / p[1:]))
    return z


def precipitable_water_mm(p_hpa, q_kgkg, psfc_hpa):
    p = np.asarray(p_hpa, "f8") * 100
    q = np.asarray(q_kgkg, "f8")
    ps = psfc_hpa * 100 if np.isfinite(psfc_hpa) and psfc_hpa > p[0] / 100 else p[0]
    pe = np.concatenate([[ps], 0.5 * (p[1:] + p[:-1]), [max(p[-1] - 0.5 * (p[-2] - p[-1]), 0)]])
    return float(np.sum(q * (pe[:-1] - pe[1:])) / G)  # kg m-2 == mm


def column_path(p_hpa, x_kgkg, psfc_hpa):
    """Vertically integrated mass (kg m-2) of a mixing ratio, same layering as PW."""
    return precipitable_water_mm(p_hpa, np.nan_to_num(np.asarray(x_kgkg, "f8")), psfc_hpa)
