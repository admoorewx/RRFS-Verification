"""Lambert-conformal model grid geometry (GRIB2 template 3.30; e.g. the RRFS/HRRR 3-km CONUS grid), station lookup, wind rotation,
and thermodynamic helpers shared by the GRIB pipeline.

Grid parameters are read from the GRIB2 section 3 keys (see build_grid_from_message);
the values below are only the expected ones and are asserted against the file.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pyproj

EARTH_R = 6371229.0  # shapeOfTheEarth = 6


def grid_params_from_gid(gid) -> dict:
    import eccodes
    g = lambda k: eccodes.codes_get(gid, k)
    p = dict(
        Ni=g("Ni"), Nj=g("Nj"),
        la1=g("latitudeOfFirstGridPointInDegrees"), lo1=g("longitudeOfFirstGridPointInDegrees"),
        lad=g("LaDInDegrees"), lov=g("LoVInDegrees"),
        latin1=g("Latin1InDegrees"), latin2=g("Latin2InDegrees"),
        dx=g("DxInMetres"), dy=g("DyInMetres"),
        shape=g("shapeOfTheEarth"), uv_rel=g("uvRelativeToGrid"),
        res_comp_flags=g("resolutionAndComponentFlags"),
        scanning=g("scanningMode"), template=g("gridDefinitionTemplateNumber"),
    )
    assert p["template"] == 30 and p["shape"] == 6, p
    return p


def make_proj(p: dict) -> pyproj.Proj:
    lov = p["lov"] - 360 if p["lov"] > 180 else p["lov"]
    return pyproj.Proj(proj="lcc", lat_1=p["latin1"], lat_2=p["latin2"], lat_0=p["lad"],
                       lon_0=lov, R=EARTH_R, units="m")


class Grid:
    def __init__(self, p: dict):
        self.p = p
        self.proj = make_proj(p)
        lo1 = p["lo1"] - 360 if p["lo1"] > 180 else p["lo1"]
        self.x0, self.y0 = self.proj(lo1, p["la1"])
        self.dx, self.dy = p["dx"], p["dy"]
        self.Ni, self.Nj = p["Ni"], p["Nj"]
        lat1, lat2 = np.deg2rad(p["latin1"]), np.deg2rad(p["latin2"])
        if abs(lat1 - lat2) < 1e-9:
            self.cone = np.sin(lat1)
        else:
            self.cone = (np.log(np.cos(lat1)) - np.log(np.cos(lat2))) / (
                np.log(np.tan(np.pi / 4 + lat2 / 2)) - np.log(np.tan(np.pi / 4 + lat1 / 2)))
        self.lov = p["lov"] - 360 if p["lov"] > 180 else p["lov"]

    def ij(self, lat, lon):
        """Fractional (i, j) indices (i east, j north; 0-based; j=0 = south row)."""
        x, y = self.proj(lon, lat)
        return (np.asarray(x) - self.x0) / self.dx, (np.asarray(y) - self.y0) / self.dy

    def latlon(self, i, j):
        x = self.x0 + np.asarray(i, float) * self.dx
        y = self.y0 + np.asarray(j, float) * self.dy
        lon, lat = self.proj(x, y, inverse=True)
        return lat, lon

    def rot_angle(self, lon):
        """Angle (rad) between grid +y and true north at longitude lon (NCEP convention)."""
        dlon = (np.asarray(lon) - self.lov + 180.0) % 360.0 - 180.0
        return self.cone * np.deg2rad(dlon)

    def to_earth(self, ug, vg, lon):
        """Rotate grid-relative (u,v) to earth-relative."""
        a = self.rot_angle(lon)
        c, s = np.cos(a), np.sin(a)
        return c * ug + s * vg, -s * ug + c * vg


def haversine_km(lat1, lon1, lat2, lon2):
    la1, la2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dla = la2 - la1
    dlo = np.deg2rad(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin(dla / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(dlo / 2) ** 2
    return 2 * EARTH_R / 1000 * np.arcsin(np.sqrt(a))


CORNERS = [("c00", 0, 0), ("c10", 1, 0), ("c01", 0, 1), ("c11", 1, 1)]  # cXY: X=i offset, Y=j offset


def station_lookup(grid: Grid, stations: pd.DataFrame, terrain: np.ndarray,
                   halo: int) -> pd.DataFrame:
    """Long table: one row per station x point (c00,c10,c01,c11,interp)."""
    rows = []
    for _, s in stations.iterrows():
        fi, fj = grid.ij(s.lat, s.lon)
        fi, fj = float(fi), float(fj)
        i0, j0 = int(np.floor(fi)), int(np.floor(fj))
        in_dom = 0 <= i0 and i0 + 1 < grid.Ni and 0 <= j0 and j0 + 1 < grid.Nj
        dx, dy = fi - i0, fj - j0
        w = {"c00": (1 - dx) * (1 - dy), "c10": dx * (1 - dy), "c01": (1 - dx) * dy, "c11": dx * dy}
        corner_rows = []
        for name, oi, oj in CORNERS:
            ii, jj = i0 + oi, j0 + oj
            mlat, mlon = grid.latlon(ii, jj)
            elev = float(terrain[jj, ii]) if in_dom else np.nan
            corner_rows.append(dict(point=name, grid_i=ii, grid_j=jj, model_lat=float(mlat),
                                    model_lon=float(mlon), model_elev_m=elev,
                                    dist_km=float(haversine_km(s.lat, s.lon, mlat, mlon)),
                                    weight=w[name],
                                    rot_angle_deg=float(np.rad2deg(grid.rot_angle(mlon)))))
        dists = [r["dist_km"] for r in corner_rows]
        near = corner_rows[int(np.argmin(dists))]
        for r in corner_rows:
            r["is_nearest"] = r is near
        interp_elev = sum(r["weight"] * r["model_elev_m"] for r in corner_rows)
        corner_rows.append(dict(point="interp", grid_i=fi, grid_j=fj, model_lat=float(s.lat),
                                model_lon=float(s.lon), model_elev_m=interp_elev, dist_km=0.0,
                                weight=np.nan, is_nearest=False,
                                rot_angle_deg=float(np.rad2deg(grid.rot_angle(s.lon)))))
        base = dict(icao=s.icao, wmo=int(s.wmo), stn_lat=float(s.lat), stn_lon=float(s.lon),
                    stn_elev_m=float(s.elev_m) if pd.notna(s.elev_m) else np.nan,
                    frac_i=fi, frac_j=fj, in_domain=in_dom, nearest_point=near["point"],
                    halo_ci=near["grid_i"], halo_cj=near["grid_j"], halo_half_width=halo)
        for r in corner_rows:
            rows.append({**base, **r})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ thermodynamics
def dewpoint_from_q(q_kgkg, p_hpa):
    """Dewpoint (C) from specific humidity and pressure, Bolton (1980) eq. 11 inverted.
    e = q p / (0.622 + 0.378 q)."""
    q = np.maximum(np.asarray(q_kgkg, dtype=np.float64), 1e-10)
    e = q * p_hpa / (0.622 + 0.378 * q)
    ln = np.log(e / 6.112)
    return (243.5 * ln / (17.67 - ln)).astype(np.float32)
