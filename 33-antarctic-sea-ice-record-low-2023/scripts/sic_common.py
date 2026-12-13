#!/usr/bin/env python
"""Shared helpers for NSIDC-0051 v2 Southern-Hemisphere sea-ice concentration."""
import re
from pathlib import Path
import numpy as np
import xarray as xr
import cartopy.crs as ccrs

CELL_KM2 = 25.0 * 25.0          # 25 km grid -> 625 km^2 per cell
EDGE = 0.15                      # 15% concentration = sea-ice edge (NSIDC convention)

# NSIDC South polar stereographic (EPSG:3976): origin -90, true scale -70, lon 0.
SIC_CRS = ccrs.Stereographic(central_latitude=-90.0,
                             true_scale_latitude=-70.0,
                             central_longitude=0.0)

_DATE8 = re.compile(r"_(\d{8})_v2")      # daily granules only (skip monthly _YYYYMM_)

def daily_files(folder):
    """Return {datetime.date: path} for daily granules in a folder."""
    import datetime as dt
    out = {}
    for p in sorted(Path(folder).glob("*.nc")):
        m = _DATE8.search(p.name)
        if not m:
            continue
        d = dt.datetime.strptime(m.group(1), "%Y%m%d").date()
        out[d] = p
    return out

def _icecon_var(ds):
    for v in ds.data_vars:
        if v.endswith("ICECON"):
            return v
    raise KeyError("no *_ICECON variable")

def read_conc(path):
    """Concentration as float32 in [0,1]; non-ocean flags (>1.0) -> NaN."""
    ds = xr.open_dataset(path)
    v = _icecon_var(ds)
    a = ds[v].isel(time=0).values.astype("float32")
    ds.close()
    a[a > 1.0] = np.nan          # land / coast / pole hole / missing
    return a

def grid_xy(path):
    ds = xr.open_dataset(path)
    x = ds["x"].values.astype("float64")
    y = ds["y"].values.astype("float64")
    ds.close()
    return x, y

def extent_km2(conc):
    """Sea-ice extent: area of cells with concentration >= 15%."""
    return float(np.nansum(conc >= EDGE) * CELL_KM2)
