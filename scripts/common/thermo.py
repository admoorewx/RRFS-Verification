"""Small, dependency-free thermodynamic and wind helpers shared by the pairing stage.

All moisture conversions use the Bolton (1980) Magnus fit over water (6.112 hPa, 17.67, 243.5 C), the same
constants the BUFKIT (D-207) and GRIB (D-302) stages use to derive Td from specific humidity, so obs and model
Td / mixing ratio are computed consistently.
"""
from __future__ import annotations

import numpy as np

EPS = 0.622
MS_PER_KT = 0.514444


def vapor_pressure_hpa(td_c):
    """Saturation vapour pressure at the dewpoint (= actual vapour pressure), Bolton (1980)."""
    td = np.asarray(td_c, dtype="f8")
    return 6.112 * np.exp(17.67 * td / (td + 243.5))


def mixing_ratio_gkg_from_td(td_c, p_hpa):
    e = vapor_pressure_hpa(td_c)
    p = np.asarray(p_hpa, dtype="f8")
    with np.errstate(invalid="ignore", divide="ignore"):
        w = 1000.0 * EPS * e / (p - e)
    return np.where(np.isfinite(w) & (w >= 0), w, np.nan)


def mixing_ratio_gkg_from_q(q_gkg):
    q = np.asarray(q_gkg, dtype="f8") / 1000.0
    return 1000.0 * q / (1.0 - q)


def dewpoint_c_from_q(q_gkg, p_hpa):
    """Td from specific humidity (g/kg) and pressure: e = q p / (0.622 + 0.378 q), Bolton inversion."""
    q = np.clip(np.asarray(q_gkg, dtype="f8") / 1000.0, 1e-10, None)
    e = q * np.asarray(p_hpa, dtype="f8") / (EPS + (1 - EPS) * q)
    lne = np.log(e / 6.112)
    return 243.5 * lne / (17.67 - lne)


def wind_speed(u, v):
    return np.hypot(u, v)


def wind_dir(u, v):
    """Meteorological direction (deg, where the wind blows FROM); NaN for calm."""
    d = (270.0 - np.degrees(np.arctan2(v, u))) % 360.0
    return np.where(np.hypot(u, v) > 0, d, np.nan)


def circ_diff(a_deg, b_deg):
    """Signed circular difference a - b in (-180, 180]."""
    d = (np.asarray(a_deg) - np.asarray(b_deg) + 180.0) % 360.0 - 180.0
    return np.where(d == -180.0, 180.0, d)
