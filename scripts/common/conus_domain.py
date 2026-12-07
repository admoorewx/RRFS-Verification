"""Lightweight in-domain test for the RRFS 3-km CONUS output grid (obs stage; no GRIB needed).

Grid read from the GRIB2 header of rrfs.20261201/00/rrfs.t00z.prslev.3km.f000.conus.grib2 on 2026-12-07:
Lambert conformal, Nx=1799, Ny=1059, Dx=Dy=3000 m, LaD=Latin1=Latin2=38.5, LoV=262.5 (-97.5),
first grid point 21.1381N 237.28E, sphere R=6371229 m. Identical to the HRRR CONUS grid.
(The GRIB stage has the full grid toolkit in scripts/common/rrfs_grid.py.)
"""
from __future__ import annotations

import numpy as np
from pyproj import Proj

NX, NY, DX = 1799, 1059, 3000.0
_P = Proj(proj="lcc", lat_1=38.5, lat_2=38.5, lat_0=38.5, lon_0=-97.5, R=6371229.0)
_X0, _Y0 = _P(-122.72, 21.1381)


def grid_ij(lat, lon):
    x, y = _P(np.asarray(lon), np.asarray(lat))
    return (x - _X0) / DX, (y - _Y0) / DX


def in_rrfs_conus(lat, lon, margin: int = 2) -> bool:
    i, j = grid_ij(lat, lon)
    return bool(margin <= i <= NX - 1 - margin and margin <= j <= NY - 1 - margin)
