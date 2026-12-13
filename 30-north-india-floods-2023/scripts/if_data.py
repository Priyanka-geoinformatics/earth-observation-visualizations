"""Data loaders for the North India flood viz.

get_temp(dt) -> lat, lon, T2M (degrees C)          [MERRA-2, global, time-interp]
get_wind(dt) -> lat, lon, U10M, V10M (m/s)         [MERRA-2, global, time-interp]
get_rain(dt) -> scalar box-mean rainfall (mm/day)  [GPM IMERG Final daily, time-interp]
"""
import glob, os, re, datetime as _dt
import numpy as np, xarray as xr
import config as C

# ---------------- MERRA-2 (temperature + wind) ----------------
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
    k = 0 if j <= 0 else len(tt) - 1
    if which == "T":
        return la, lo, T[k]
    return la, lo, U[k], V[k]


def get_temp(dt):
    return _interp(dt, "T")


def get_wind(dt):
    return _interp(dt, "UV")


# ---------------- GPM IMERG Final daily (rainfall gauge) ----------------
_rain_series = None   # (times[np.datetime64], values[mm/day])


def _build_rain_series():
    """Box-mean daily rainfall over C.GAUGE_BOX, one value per IMERG day file."""
    global _rain_series
    files = sorted(glob.glob(f"{C.IMERG_DIR}/*.nc4") + glob.glob(f"{C.IMERG_DIR}/*.HDF5"))
    times, vals = [], []
    B = C.GAUGE_BOX
    for f in files:
        try:
            d = xr.open_dataset(f, group="Grid")
        except Exception:
            d = xr.open_dataset(f)
        pv = d["precipitation"]
        lon = d["lon"].values
        lat = d["lat"].values
        arr = np.squeeze(pv.values).astype("f4")
        # orient to (lat, lon)
        if arr.shape == (len(lon), len(lat)):
            arr = arr.T
        arr = np.where(arr < 0, np.nan, arr)            # fill value -> NaN
        # mm/hr (daily mean rate) -> mm/day if needed
        units = str(pv.attrs.get("units", "")).lower()
        scale = 24.0 if ("hr" in units or "hour" in units or units == "") else 1.0
        mlon = (lon >= B["W"]) & (lon <= B["E"])
        mlat = (lat >= B["S"]) & (lat <= B["N"])
        box = arr[np.ix_(mlat, mlon)]
        vals.append(float(np.nanmean(box)) * scale)
        # day-center time (12:00 UTC) from the time coord or the filename
        try:
            tt = np.datetime64(d["time"].values[0]) + np.timedelta64(12, "h")
        except Exception:
            import re
            m = re.search(r"(\d{8})", f)
            tt = np.datetime64(_dt.datetime.strptime(m.group(1), "%Y%m%d") + _dt.timedelta(hours=12))
        times.append(tt)
    order = np.argsort(times)
    _rain_series = (np.array(times)[order], np.array(vals)[order])
    return _rain_series


def get_rain(dt):
    s = _rain_series if _rain_series is not None else _build_rain_series()
    tt, vv = s
    if len(tt) == 0:
        return 0.0
    tdt = np.datetime64(dt)
    if tdt <= tt[0]:
        return float(vv[0])
    if tdt >= tt[-1]:
        return float(vv[-1])
    j = int(np.searchsorted(tt, tdt))
    w = float((tdt - tt[j - 1]) / (tt[j] - tt[j - 1]))
    return float((1 - w) * vv[j - 1] + w * vv[j])


# ---------------- GPM IMERG daily FIELD (globe overlay) ----------------
_rain_days = None      # sorted [(center_time np.datetime64, "YYYYMMDD", filepath)]
_rain_fields = {}      # "YYYYMMDD" -> (lat ascending, lon, precip mm/day 2D)


def _rain_day_list():
    global _rain_days
    if _rain_days is None:
        files = sorted(glob.glob(f"{C.IMERG_DIR}/*.nc4") + glob.glob(f"{C.IMERG_DIR}/*.HDF5"))
        items = []
        for f in files:
            m = re.search(r"(\d{8})", os.path.basename(f))
            if not m:
                continue
            day = m.group(1)
            ct = np.datetime64(_dt.datetime.strptime(day, "%Y%m%d") + _dt.timedelta(hours=12))
            items.append((ct, day, f))
        items.sort(key=lambda x: x[0])
        _rain_days = items
    return _rain_days


def _rain_day_field(day, path):
    """Load one IMERG daily file as a global (lat-ascending, lon) field in mm/day."""
    if day not in _rain_fields:
        try:
            d = xr.open_dataset(path, group="Grid")
        except Exception:
            d = xr.open_dataset(path)
        pv = d["precipitation"]
        lon = d["lon"].values
        lat = d["lat"].values
        arr = np.squeeze(pv.values).astype("f4")
        if arr.shape == (len(lon), len(lat)):          # orient to (lat, lon)
            arr = arr.T
        arr = np.where(arr < 0, np.nan, arr)
        units = str(pv.attrs.get("units", "")).lower()
        scale = 24.0 if ("hr" in units or "hour" in units or units == "") else 1.0
        arr = np.nan_to_num(arr * scale, nan=0.0)
        if lat[0] > lat[-1]:                           # ensure ascending lat
            lat = lat[::-1]; arr = arr[::-1, :]
        _rain_fields[day] = (lat, lon, arr)
        if len(_rain_fields) > 5:
            _rain_fields.pop(next(iter(_rain_fields)))
    return _rain_fields[day]


def get_rain_field(dt):
    """Global IMERG rain field (lat, lon, mm/day) time-interpolated between the
    two bracketing daily files (each centered at 12:00 UTC)."""
    days = _rain_day_list()
    if not days:
        return None
    cts = [c for c, _, _ in days]
    tdt = np.datetime64(dt)
    if tdt <= cts[0]:
        _, d, p = days[0]; return _rain_day_field(d, p)
    if tdt >= cts[-1]:
        _, d, p = days[-1]; return _rain_day_field(d, p)
    j = int(np.searchsorted(cts, tdt))
    c0, d0, p0 = days[j - 1]
    c1, d1, p1 = days[j]
    la, lo, A = _rain_day_field(d0, p0)
    _, _, B = _rain_day_field(d1, p1)
    w = float((tdt - c0) / (c1 - c0))
    return la, lo, (1.0 - w) * A + w * B
