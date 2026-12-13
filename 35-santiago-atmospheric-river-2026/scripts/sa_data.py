"""IMERG data loader for the Santiago atmospheric-river visualization.

get_imerg(dt) -> (lat, lon, rain, snow) cropped to DOMAIN, linearly interpolated
in time between the two bounding half-hourly granules. Rain vs. snow is split by
probabilityLiquidPrecipitation: cells with < LIQUID_PROB_SPLIT %% liquid go to the
snow field, the rest to the rain field.
"""
import glob, re, datetime as _dt
import numpy as np, h5py
import config as C

_INDEX = None


def _index():
    """Build (sorted files, times) index once."""
    global _INDEX
    if _INDEX is None:
        files = sorted(glob.glob(f"{C.IMERG_DIR}/*.HDF5"))
        times = []
        for f in files:
            m = re.search(r"3IMERG\.(\d{8})-S(\d{6})", f)
            times.append(_dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S"))
        _INDEX = (np.array(files), np.array(times))
    return _INDEX


_crop = None   # cached (iy, ix, lat2, lon2)


def _read(path):
    """Read one granule, crop to DOMAIN, return (lat2, lon2, rain, snow) with NaN where dry."""
    global _crop
    with h5py.File(path, "r") as h:
        lat = h["Grid/lat"][:]
        lon = h["Grid/lon"][:]
        precip = h["Grid/precipitation"][0].astype("f4").T          # (lon,lat) -> (lat,lon)
        try:
            pliq = h["Grid/probabilityLiquidPrecipitation"][0].astype("f4").T
        except KeyError:
            pliq = np.full_like(precip, 100.0)
    if _crop is None:
        ix = np.where((lon >= C.DOMAIN["W"]) & (lon <= C.DOMAIN["E"]))[0]
        iy = np.where((lat >= C.DOMAIN["S"]) & (lat <= C.DOMAIN["N"]))[0]
        _crop = (iy, ix, lat[iy], lon[ix])
    iy, ix, lat2, lon2 = _crop
    precip = precip[np.ix_(iy, ix)]
    pliq = pliq[np.ix_(iy, ix)]
    precip = np.where(precip < 0, np.nan, precip)
    is_snow = pliq < C.LIQUID_PROB_SPLIT
    rain = np.where(is_snow, np.nan, precip)
    snow = np.where(is_snow, precip, np.nan)
    return lat2, lon2, rain, snow


def get_imerg(when):
    """Bilinear-in-time rain & snow fields at an arbitrary UTC datetime."""
    files, times = _index()
    if len(files) == 0:
        raise RuntimeError("no IMERG granules downloaded yet")
    if when <= times[0]:
        return _read(files[0])
    if when >= times[-1]:
        return _read(files[-1])
    j = np.searchsorted(times, when)
    t_a, t_b = times[j - 1], times[j]
    la, lo, ra, sa = _read(files[j - 1])
    _,  _,  rb, sb = _read(files[j])
    w = (when - t_a).total_seconds() / (t_b - t_a).total_seconds()

    def lerp(a, b):
        # NaN means "dry"; treat as 0 for blending so rain fades in/out smoothly.
        a0 = np.where(np.isnan(a), 0.0, a)
        b0 = np.where(np.isnan(b), 0.0, b)
        out = (1 - w) * a0 + w * b0
        return np.where(out < C.RAIN_MIN, np.nan, out)

    return la, lo, lerp(ra, rb), lerp(sa, sb)
