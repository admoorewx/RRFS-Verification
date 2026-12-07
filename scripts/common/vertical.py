"""Vertical interpolation helpers (pairing stage, D-401..D-404).

Rules
- Linear in height for the AGL grid; linear in ln(p) for the pressure levels.
- Never extrapolate: targets outside [lowest, highest] valid source level are NaN.
- Optional maximum gap: a target is NaN when the two valid source levels that bracket it are further apart
  (in height) than max_gap_m (protects against bridging obs data gaps).
"""
from __future__ import annotations

import numpy as np


def interp_nogap(x_src, y_src, x_tgt, max_gap=None, gap_coord=None):
    """Linear interpolation of y(x) to x_tgt with NaN outside the valid source range.

    x_src must be increasing. Non-finite y (or x) source points are ignored. If max_gap is given, gap_coord
    (same length as x_src, e.g. height in m) defines the gap length between the bracketing valid points.
    """
    x_src = np.asarray(x_src, dtype="f8")
    y_src = np.asarray(y_src, dtype="f8")
    x_tgt = np.asarray(x_tgt, dtype="f8")
    out = np.full(x_tgt.shape, np.nan)
    ok = np.isfinite(x_src) & np.isfinite(y_src)
    if ok.sum() < 1:
        return out
    xs, ys = x_src[ok], y_src[ok]
    if ok.sum() == 1:
        out[x_tgt == xs[0]] = ys[0]
        return out
    inside = (x_tgt >= xs[0]) & (x_tgt <= xs[-1]) & np.isfinite(x_tgt)
    if not inside.any():
        return out
    out[inside] = np.interp(x_tgt[inside], xs, ys)
    if max_gap is not None:
        gc = np.asarray(gap_coord if gap_coord is not None else x_src, dtype="f8")[ok]
        hi = np.searchsorted(xs, x_tgt[inside], side="left")
        hi = np.clip(hi, 1, len(xs) - 1)
        exact = xs[hi] == x_tgt[inside]
        lo = hi - 1
        gap = np.abs(gc[hi] - gc[lo])
        bad = (gap > max_gap) & ~exact
        idx = np.flatnonzero(inside)
        out[idx[bad]] = np.nan
    return out


def monotonic_mask(z):
    """Mask keeping only samples whose height exceeds every earlier height (drops descent/stalls)."""
    z = np.asarray(z, dtype="f8")
    zz = np.where(np.isfinite(z), z, -np.inf)
    prev_max = np.maximum.accumulate(np.concatenate([[-np.inf], zz[:-1]]))
    return np.isfinite(z) & (zz > prev_max)
