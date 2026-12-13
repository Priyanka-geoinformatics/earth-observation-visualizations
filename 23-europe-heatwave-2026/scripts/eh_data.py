"""MERRA-2 loaders for the Europe heatwave viz (global grid, time-interpolated).

get_temp(dt) -> lat, lon, T2M in degrees C
get_wind(dt) -> lat, lon, U10M, V10M in m/s
Files are global daily tavg1 (hourly); fields are read whole (361x576 is tiny).
"""
import glob, datetime as _dt
import numpy as np, xarray as xr
import config as C

_ds = {}   # day -> (lat, lon, T2M, U, V, times)


def _day(day):
    if day not in _ds:
        f = glob.glob(f"{C.MERRA_DIR}/*{day}*.nc4")[0]
        d = xr.open_dataset(f)
        _ds[day] = (d.lat.values, d.lon.values,
                    d.T2M.values - 273.15, d.U10M.values, d.V10M.values,
                    np.array([np.datetime64(t) for t in d.time.values]))
        if len(_ds) > 6:
            _ds.pop(next(iter(_ds)))
    return _ds[day]


def _interp(dt, which):
    """Linear-in-time sample; which in {'T','UV'}."""
    day = dt.strftime("%Y%m%d")
    la, lo, T, U, V, tt = _day(day)
    tdt = np.datetime64(dt)
    j = int(np.searchsorted(tt, tdt))
    if 0 < j < len(tt):
        t0, t1 = tt[j - 1], tt[j]
        w = float(np.clip((tdt - t0) / (t1 - t0), 0, 1))
        if which == "T":
            return la, lo, (1 - w) * T[j - 1] + w * T[j]
        return la, lo, (1 - w) * U[j - 1] + w * U[j], (1 - w) * V[j - 1] + w * V[j]
    # clamp at day edges (good enough; neighbouring hour)
    k = 0 if j <= 0 else len(tt) - 1
    if which == "T":
        return la, lo, T[k]
    return la, lo, U[k], V[k]


def get_temp(dt):
    return _interp(dt, "T")


def get_wind(dt):
    return _interp(dt, "UV")
