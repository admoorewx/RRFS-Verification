"""Derived sounding parameters (MetPy) computed on the common 100-m AGL grid (D-408, D-409).

Every profile (RAOB and every model source/point) is passed through exactly the same function on the same
grid, so the model-minus-obs differences compare like with like. Level 0 is the surface/screen level.

MU parcel (D-022): the most-unstable search skips the surface/screen level. It covers the grid levels from
mu_min_agl_m up to the top of the lowest mu_depth_hpa (300 hPa) above the surface. mu_min_agl_m is MU_MIN_AGL_M
(100 m) for the RAOB; for a model profile build_pairs passes max(100 m, height of the lowest native model level), so
the first candidate level is interpolated between native model levels only, never toward the 2 m value. MUCAPE
therefore never starts from a model 2 m value or a RAOB surface ob. SBCAPE/SBCIN are still
computed (they are kept in derived.parquet for reference) but are no longer part of the analysis.
"""
from __future__ import annotations

import warnings

import numpy as np

warnings.filterwarnings("ignore")
import metpy.calc as mpcalc  # noqa: E402
from metpy.units import units  # noqa: E402

DERIVED_VERSION = "d3"   # bump when the computation changes (invalidates the per-profile cache)
# d2 -> d3 (D-022) changed only these parameters; build_pairs reuses the cached d2 values of every other parameter
PREV_VERSION = "d2"
CHANGED_SINCE_PREV = ["mucape", "mucin"]
MU_MIN_AGL_M = 100.0     # lowest level a most-unstable parcel may start from (both engines; D-022)

PARAMS = [
    "sbcape", "sbcin", "mlcape", "mlcin", "mucape", "mucin", "sb_lcl_agl_m",
    "lr_0_3km_ckm", "lr_700_500_ckm", "pw_mm", "shear_0_1km_ms", "shear_0_6km_ms",
    "srh_0_1km_m2s2", "srh_0_3km_m2s2", "bunkers_rm_u_ms", "bunkers_rm_v_ms",
    "fzl_agl_m", "sbi_strength_c", "mean_u_0_1km_ms", "mean_v_0_1km_ms",
]


def _q(x, unit):
    return units.Quantity(np.asarray(x, dtype="f8"), unit)


def _contig(*arrs):
    ok = np.ones(len(arrs[0]), bool)
    for a in arrs:
        ok &= np.isfinite(a)
    if not ok[0]:
        return 0
    bad = np.flatnonzero(~ok)
    return int(bad[0]) if len(bad) else len(ok)


def _moist_prep(z, p, t, td, n: int, dcfg: dict):
    """Td for the parcel calculations over the n contiguous p/T levels, or None: interior gaps filled linearly
    in height, Td = T - td_fill_depression_c above the last valid Td, Td <= T. Needs >= 10 levels and a valid Td[0]."""
    if n < 10 or not np.isfinite(td[0]):
        return None
    tdn = np.asarray(td[:n], "f8").copy()
    ok = np.isfinite(tdn)
    last = np.flatnonzero(ok)[-1]
    tdn[: last + 1] = np.interp(z[: last + 1], z[:n][ok], tdn[ok])
    tdn[last + 1:] = t[last + 1:n] - dcfg.get("td_fill_depression_c", 30)
    return np.minimum(tdn, t[:n])


def mu_floor(mu_min_agl_m=None) -> float:
    """Lowest MU start height: MU_MIN_AGL_M, raised to mu_min_agl_m when that is given and higher."""
    if mu_min_agl_m is None or not np.isfinite(mu_min_agl_m):
        return MU_MIN_AGL_M
    return max(MU_MIN_AGL_M, float(mu_min_agl_m))


def mu_start(z, mu_min_agl_m=None) -> int:
    """Index of the lowest level a most-unstable parcel may start from (first z >= mu_floor(mu_min_agl_m))."""
    k = np.flatnonzero(np.asarray(z, "f8") >= mu_floor(mu_min_agl_m) - 1e-6)
    return int(k[0]) if len(k) else len(z)


def _mu(z, p, t, tdn, dcfg: dict, mu_min_agl_m=None) -> dict:
    """MUCAPE/MUCIN (D-022). The profile handed to MetPy starts at mu_start(z), and the search depth is shortened
    so that the layer still ends mu_depth_hpa above the surface. (Truncating the arrays rather than passing
    bottom=: MetPy 1.7 most_unstable_parcel returns the index within the searched layer, which
    most_unstable_cape_cin then uses on the full profile.)"""
    out = {}
    k0 = mu_start(z, mu_min_agl_m)
    if len(p) - k0 < 2:
        return out
    depth = dcfg.get("mu_depth_hpa", 300) - (p[0] - p[k0])
    if depth <= 0:
        return out
    try:
        c, ci = mpcalc.most_unstable_cape_cin(_q(p[k0:], "hPa"), _q(t[k0:], "degC"), _q(tdn[k0:], "degC"),
                                              depth=_q(depth, "hPa"))
        out["mucape"], out["mucin"] = max(float(c.m), 0.0), min(float(ci.m), 0.0)
    except Exception:
        pass
    return out


def compute_changed(z, p, t, td, u, v, dcfg: dict, mu_min_agl_m=None) -> dict:
    """Only the CHANGED_SINCE_PREV parameters, exactly as compute() gives them (used to update cached
    PREV_VERSION values without recomputing everything)."""
    out = {k: np.nan for k in CHANGED_SINCE_PREV}
    z = np.asarray(z, "f8"); p = np.asarray(p, "f8"); t = np.asarray(t, "f8"); td = np.asarray(td, "f8")
    n = _contig(p, t)
    tdn = _moist_prep(z, p, t, td, n, dcfg)
    if tdn is not None:
        out.update(_mu(z[:n], p[:n], t[:n], tdn, dcfg, mu_min_agl_m))
    return out


def compute(z, p, t, td, u, v, dcfg: dict, mu_min_agl_m=None) -> dict:
    """z (m AGL, uniform grid starting at 0), p (hPa), t/td (C), u/v (m/s). Returns PARAMS -> float.
    mu_min_agl_m: lowest MU parcel start height (default MU_MIN_AGL_M; see the module docstring)."""
    out = {k: np.nan for k in PARAMS}
    z = np.asarray(z, "f8"); p = np.asarray(p, "f8"); t = np.asarray(t, "f8")
    td = np.asarray(td, "f8").copy(); u = np.asarray(u, "f8"); v = np.asarray(v, "f8")

    # ---- temperature-only quantities
    n = _contig(p, t)
    if n >= 2:
        zz, tt, pp = z[:n], t[:n], p[:n]
        # freezing level: lowest height where T crosses from > 0 to <= 0 going up (0 if the surface is <= 0)
        if tt[0] <= 0:
            out["fzl_agl_m"] = 0.0
        else:
            k = np.flatnonzero((tt[:-1] > 0) & (tt[1:] <= 0))
            if len(k):
                i = k[0]
                out["fzl_agl_m"] = zz[i] + (zz[i + 1] - zz[i]) * tt[i] / (tt[i] - tt[i + 1])
        lay = zz <= dcfg.get("sbi_layer_m", 1000)
        if zz[lay][-1] >= dcfg.get("sbi_layer_m", 1000) - 1:
            out["sbi_strength_c"] = float(np.max(tt[lay]) - tt[0])
        if zz[-1] >= 3000:
            out["lr_0_3km_ckm"] = float((tt[0] - np.interp(3000, zz, tt)) / 3.0)
        lp = np.log(pp)
        if pp[0] >= 700 and pp[-1] <= 500:
            t7, t5 = np.interp(np.log([700, 500]), lp[::-1], tt[::-1])
            z7, z5 = np.interp(np.log([700, 500]), lp[::-1], zz[::-1])
            out["lr_700_500_ckm"] = float((t7 - t5) / ((z5 - z7) / 1000.0))

    # ---- moisture/parcel quantities
    tdn = _moist_prep(z, p, t, td, n, dcfg)
    if tdn is not None:
        P, T, TD = _q(p[:n], "hPa"), _q(t[:n], "degC"), _q(tdn, "degC")
        try:
            c, ci = mpcalc.surface_based_cape_cin(P, T, TD)
            out["sbcape"], out["sbcin"] = max(float(c.m), 0.0), min(float(ci.m), 0.0)
        except Exception:
            pass
        try:
            c, ci = mpcalc.mixed_layer_cape_cin(P, T, TD, depth=_q(dcfg.get("ml_depth_hpa", 100), "hPa"))
            out["mlcape"], out["mlcin"] = max(float(c.m), 0.0), min(float(ci.m), 0.0)
        except Exception:
            pass
        out.update(_mu(z[:n], p[:n], t[:n], tdn, dcfg, mu_min_agl_m))
        try:
            plcl, _ = mpcalc.lcl(P[0], T[0], TD[0])
            out["sb_lcl_agl_m"] = float(np.interp(np.log(plcl.m), np.log(p[:n])[::-1], z[:n][::-1]))
        except Exception:
            pass
        top = dcfg.get("pw_top_hpa", 300)
        if p[n - 1] <= top:
            try:
                out["pw_mm"] = float(mpcalc.precipitable_water(P, TD, top=_q(top, "hPa")).to("mm").m)
            except Exception:
                pass

    # ---- kinematics
    m = _contig(u, v)
    if m >= 2:
        zz, uu, vv = z[:m], u[:m], v[:m]
        for name, d in (("shear_0_1km_ms", 1000), ("shear_0_6km_ms", 6000)):
            if zz[-1] >= d:
                out[name] = float(np.hypot(np.interp(d, zz, uu) - uu[0], np.interp(d, zz, vv) - vv[0]))
        if zz[-1] >= 1000:
            sel = zz <= 1000
            out["mean_u_0_1km_ms"], out["mean_v_0_1km_ms"] = float(uu[sel].mean()), float(vv[sel].mean())
        pk = _contig(p[:m])
        if zz[-1] >= 6000 and pk >= m:
            try:
                Z, U, V = _q(zz, "m"), _q(uu, "m/s"), _q(vv, "m/s")
                rm, _, _ = mpcalc.bunkers_storm_motion(_q(p[:m], "hPa"), U, V, Z)
                out["bunkers_rm_u_ms"], out["bunkers_rm_v_ms"] = float(rm[0].m), float(rm[1].m)
                for name, d in (("srh_0_1km_m2s2", 1000), ("srh_0_3km_m2s2", 3000)):
                    _, _, tot = mpcalc.storm_relative_helicity(Z, U, V, _q(d, "m"), storm_u=rm[0], storm_v=rm[1])
                    out[name] = float(tot.m)
            except Exception:
                pass
    return out
