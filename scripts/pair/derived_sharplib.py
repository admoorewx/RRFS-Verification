"""Derived sounding parameters computed with SHARPlib (nwsspc.sharp.calc; Halbert, NOAA/SPC), D-018.

Second engine next to derived.py (MetPy), for checking the derived-parameter analysis. It is given exactly the same
input as the MetPy engine: the same 100-m AGL profile, the same contiguous-level cut, the same dew-point gap fill
(interior gaps interpolated in height; above the last valid Td, Td = T - td_fill_depression_c), the same mixed-layer
depth, most-unstable search depth and PW top (config pairs.derived). Differences therefore come from the packages:

  * Both integrate buoyancy from virtual temperature (parcel and environment; MetPy 1.7 cape_cin documents T_v),
    so the virtual-temperature correction is NOT a difference between them. SHARPlib integrates buoyancy in height
    (g * (Tv_p - Tv_e) / Tv_e dz); MetPy integrates R_d (Tv_p - Tv_e) d ln p.
  * Moist ascent: CM1 pseudoadiabat (liquid only), through SHARPlib's lookup table (built once per process with
    0.5 hPa steps and 0.001 K convergence), vs MetPy's moist_lapse ODE solution.
  * MU parcel (search from 100 m AGL in both, D-022): SHARPlib lifts every level in the search layer and keeps the largest CAPE; MetPy takes the level of
    highest theta-e.
  * LFC/EL: SHARPlib takes the LFC-EL pair with the most CAPE; MetPy takes the lowest LFC / highest EL by default.
  * Bunkers right mover: SHARPlib Bunkers (2000) with a pressure-weighted 0-6 km mean wind and 0-6 km shear;
    MetPy uses the 0-0.5 km to 5.5-6 km mean-wind shear.

SHARPlib computes: SB/ML/MU CAPE and CIN, SB LCL height, PW, 0-3 km and 700-500 hPa lapse rates, 0-1/0-6 km bulk
shear, 0-1/0-3 km SRH and the Bunkers right-mover motion (COMPUTED). The other PARAMS (freezing level, SBI strength,
0-1 km mean wind) are plain arithmetic: they are filled with the same code as derived.py (basic()), so either engine
can be the primary one (the regime classification needs them).
"""
from __future__ import annotations

import numpy as np

from scripts.pair.derived import PARAMS, _contig, mu_start

VERSION = "s2"     # bump when this computation changes (invalidates the SHARPlib caches); s2: MU search from 100 m (D-022)
COMPUTED = ["sbcape", "sbcin", "mlcape", "mlcin", "mucape", "mucin", "sb_lcl_agl_m", "lr_0_3km_ckm",
            "lr_700_500_ckm", "pw_mm", "shear_0_1km_ms", "shear_0_6km_ms", "srh_0_1km_m2s2", "srh_0_3km_m2s2",
            "bunkers_rm_u_ms", "bunkers_rm_v_ms"]

_LIFTER = None


def _lifter():
    """CM1 pseudoadiabatic lifter via a lookup table (built once per process; thread-safe data, one lifter each)."""
    global _LIFTER
    if _LIFTER is None:
        from nwsspc.sharp.calc import parcel, thermo
        cm1 = parcel.lifter_cm1()
        cm1.ma_type = thermo.adiabat.pseudo_liq
        cm1.converge = 0.001
        cm1.pressure_incr = 50.0
        _LIFTER = parcel.lifter_lut(parcel.lut_data(cm1))
    return _LIFTER


def basic(z, t, u, v, n: int, dcfg: dict) -> dict:
    """Freezing level, SBI strength and 0-1 km mean wind: the same arithmetic as derived.compute
    (n = contiguous p/T levels, as there)."""
    out = {}
    if n >= 2:
        zz, tt = z[:n], t[:n]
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
    m = _contig(u, v)
    if m >= 2 and z[:m][-1] >= 1000:
        sel = z[:m] <= 1000
        out["mean_u_0_1km_ms"], out["mean_v_0_1km_ms"] = float(u[:m][sel].mean()), float(v[:m][sel].mean())
    return out


def version_tag() -> str:
    from nwsspc.sharp import calc
    return f"{VERSION}-sharplib{calc.__version__}"


def compute(z, p, t, td, u, v, dcfg: dict, mu_min_agl_m=None) -> dict:
    """Same signature and units as derived.compute: z (m AGL, uniform from 0), p (hPa), t/td (C), u/v (m/s)."""
    from nwsspc.sharp.calc import constants, interp, layer, params, parcel, thermo, winds
    MISS = constants.MISSING
    val = lambda x: np.nan if (x is None or x == MISS or not np.isfinite(x)) else float(x)   # noqa: E731
    f32 = lambda a: np.ascontiguousarray(a, dtype="f4")                                      # noqa: E731
    out = {k: np.nan for k in PARAMS}
    z = np.asarray(z, "f8"); p = np.asarray(p, "f8"); t = np.asarray(t, "f8")
    td = np.asarray(td, "f8").copy(); u = np.asarray(u, "f8"); v = np.asarray(v, "f8")

    n = _contig(p, t)
    out.update(basic(z, t, u, v, n, dcfg))
    if n >= 2:
        zz, tt, pp = z[:n], t[:n], p[:n]
        if zz[-1] >= 3000:
            out["lr_0_3km_ckm"] = val(thermo.lapse_rate(layer.HeightLayer(0.0, 3000.0), f32(zz), f32(tt + 273.15)))
        if pp[0] >= 700 and pp[-1] <= 500:
            out["lr_700_500_ckm"] = val(thermo.lapse_rate(layer.PressureLayer(70000.0, 50000.0), f32(pp * 100),
                                                          f32(zz), f32(tt + 273.15)))

    if n >= 10 and np.isfinite(td[0]):
        tdn = td[:n]
        ok = np.isfinite(tdn)
        last = np.flatnonzero(ok)[-1]
        tdn[: last + 1] = np.interp(z[: last + 1], z[:n][ok], tdn[ok])        # as derived.compute
        tdn[last + 1:] = t[last + 1:n] - dcfg.get("td_fill_depression_c", 30)
        tdn = np.minimum(tdn, t[:n])
        pres, hght = f32(p[:n] * 100.0), f32(z[:n])
        tmpk, dwpk = f32(t[:n] + 273.15), f32(tdn + 273.15)
        mixr = thermo.mixratio(pres, dwpk)
        vtmp = thermo.virtual_temperature(tmpk, mixr)
        lifter = _lifter()

        def lift(pcl, tag):
            try:
                buoy = thermo.buoyancy(pcl.lift_parcel(lifter, pres), vtmp)
                cape, cinh = pcl.cape_cinh(pres, hght, buoy)
                c, ci = val(cape), val(cinh)
                out[f"{tag}cape"] = max(c, 0.0) if np.isfinite(c) else np.nan
                # no LFC -> SHARPlib leaves CINH missing; MetPy reports 0 when there is no CAPE: match that
                out[f"{tag}cin"] = min(ci, 0.0) if np.isfinite(ci) else (0.0 if out[f"{tag}cape"] == 0 else np.nan)
            except Exception:
                pass
            return pcl

        sb = lift(parcel.Parcel.surface_parcel(float(pres[0]), float(tmpk[0]), float(dwpk[0])), "sb")
        try:
            out["sb_lcl_agl_m"] = val(interp.interp_pressure(sb.lcl_pressure, pres, hght))
        except Exception:
            pass
        try:
            ml_lay = layer.PressureLayer(float(pres[0]), float(pres[0]) - 100.0 * dcfg.get("ml_depth_hpa", 100))
            lift(parcel.Parcel.mixed_layer_parcel(ml_lay, pres, thermo.theta(pres, tmpk), mixr), "ml")
        except Exception:
            pass
        try:
            # D-022: the search starts at the first level >= MU_MIN_AGL_M (not the surface/screen level) and still
            # ends mu_depth_hpa above the surface, as in derived._mu
            k0 = mu_start(z[:n], mu_min_agl_m)
            if k0 >= n - 1:
                raise ValueError("no MU search levels")
            mu_lay = layer.PressureLayer(float(pres[k0]), float(pres[0]) - 100.0 * dcfg.get("mu_depth_hpa", 300))
            mu = parcel.Parcel.most_unstable_parcel(mu_lay, lifter, pres, hght, tmpk, vtmp, dwpk)
            c, ci = val(mu.cape), val(mu.cinh)
            out["mucape"] = max(c, 0.0) if np.isfinite(c) else np.nan
            out["mucin"] = min(ci, 0.0) if np.isfinite(ci) else (0.0 if out["mucape"] == 0 else np.nan)
        except Exception:
            pass
        top = dcfg.get("pw_top_hpa", 300)
        if p[n - 1] <= top:
            try:
                out["pw_mm"] = val(params.precipitable_water(layer.PressureLayer(float(pres[0]), 100.0 * top),
                                                             pres, mixr))
            except Exception:
                pass

    m = _contig(u, v)
    if m >= 2:
        zz, uu, vv = f32(z[:m]), f32(u[:m]), f32(v[:m])
        for name, d in (("shear_0_1km_ms", 1000), ("shear_0_6km_ms", 6000)):
            if zz[-1] >= d:
                s = winds.wind_shear(layer.HeightLayer(0.0, float(d)), zz, uu, vv)
                out[name] = val(np.hypot(val(s.u), val(s.v)))
        pk = _contig(p[:m])
        if zz[-1] >= 6000 and pk >= m:
            try:
                L06 = layer.HeightLayer(0.0, 6000.0)
                rm = params.storm_motion_bunkers(f32(p[:m] * 100.0), zz, uu, vv, L06, L06, False, True)
                out["bunkers_rm_u_ms"], out["bunkers_rm_v_ms"] = val(rm.u), val(rm.v)
                if np.isfinite(out["bunkers_rm_u_ms"]):
                    for name, d in (("srh_0_1km_m2s2", 1000), ("srh_0_3km_m2s2", 3000)):
                        out[name] = val(winds.helicity(layer.HeightLayer(0.0, float(d)), rm, zz, uu, vv))
            except Exception:
                pass
    return out
