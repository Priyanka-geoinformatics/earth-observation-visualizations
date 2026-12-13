"""Data loaders for the Brown Ocean / Helene visualization.

Three layers, each time-indexed and interpolated to an arbitrary UTC datetime:
  - IMERG half-hourly precip (mm/hr)           get_imerg(dt)
  - MERRA-2 hourly 10 m winds (m/s)            get_wind(dt)
  - SMAP L4 3-hourly surface soil moisture     get_soil(dt)  (EASE grid -> regular domain grid)
"""
import glob, re, datetime as _dt
import numpy as np, h5py, xarray as xr
from scipy.interpolate import griddata

BASE = "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene/data"

# Visualization / data domain (W, E, S, N) — wide enough to fill a 16:9 camera.
# IMERG, MERRA-2 and SMAP files are global, so we can crop to any window here.
DOMAIN = dict(W=-103.0, E=-69.0, S=22.0, N=42.0)

# ----------------------------------------------------------------------------- IMERG
_IMERG = None
def _imerg_index():
    global _IMERG
    if _IMERG is None:
        files = sorted(glob.glob(f"{BASE}/imerg/*.HDF5"))
        times = []
        for f in files:
            m = re.search(r"3IMERG\.(\d{8})-S(\d{6})", f)
            d, s = m.group(1), m.group(2)
            times.append(_dt.datetime.strptime(d+s, "%Y%m%d%H%M%S"))
        _IMERG = (np.array(files), np.array(times))
    return _IMERG

_imerg_cache = {}
def _read_imerg(path):
    if path in _imerg_cache:
        return _imerg_cache[path]
    with h5py.File(path, "r") as h:
        lat = h["Grid/lat"][:]; lon = h["Grid/lon"][:]
        p = h["Grid/precipitation"][0].astype("f4").T   # (lat, lon)
    ix = np.where((lon >= DOMAIN["W"]) & (lon <= DOMAIN["E"]))[0]
    iy = np.where((lat >= DOMAIN["S"]) & (lat <= DOMAIN["N"]))[0]
    lon2, lat2 = lon[ix], lat[iy]
    p = p[np.ix_(iy, ix)]
    p[p < 0] = 0.0
    if len(_imerg_cache) > 24:
        _imerg_cache.pop(next(iter(_imerg_cache)))
    _imerg_cache[path] = (lat2, lon2, p)
    return lat2, lon2, p

def get_imerg(dt):
    files, times = _imerg_index()
    i = int(np.searchsorted(times, dt))
    i = max(1, min(i, len(times)-1))
    t0, t1 = times[i-1], times[i]
    lat, lon, p0 = _read_imerg(files[i-1])
    _,   _,   p1 = _read_imerg(files[i])
    w = (dt - t0).total_seconds() / max((t1 - t0).total_seconds(), 1)
    w = min(max(w, 0.0), 1.0)
    return lat, lon, (1-w)*p0 + w*p1

# ----------------------------------------------------------------------------- MERRA-2 wind
_wind_ds = {}
def _wind_day(day):
    if day not in _wind_ds:
        f = glob.glob(f"{BASE}/merra2/*{day}*.nc4")[0]
        ds = xr.open_dataset(f)
        sub = ds.sel(lat=slice(DOMAIN["S"]-1, DOMAIN["N"]+1),
                     lon=slice(DOMAIN["W"]-1, DOMAIN["E"]+1))
        _wind_ds[day] = (sub.lat.values, sub.lon.values,
                         sub.U10M.values, sub.V10M.values, sub.time.values)
    return _wind_ds[day]

def get_wind(dt):
    """Return lat, lon, U, V interpolated in time (hourly)."""
    # gather this hour and next across possible day boundary
    def sample(day):
        la, lo, U, V, tt = _wind_day(day)
        return la, lo, U, V, np.array([np.datetime64(t) for t in tt])
    day = dt.strftime("%Y%m%d")
    la, lo, U, V, tt = sample(day)
    tdt = np.datetime64(dt)
    j = int(np.searchsorted(tt, tdt))
    if j <= 0:
        # need previous day's last hour
        prev = (dt - _dt.timedelta(days=1)).strftime("%Y%m%d")
        try:
            la, lo, Up, Vp, ttp = sample(prev)
            U0, V0, t0 = Up[-1], Vp[-1], ttp[-1]; U1, V1, t1 = U[0], V[0], tt[0]
        except Exception:
            return la, lo, U[0], V[0]
    elif j >= len(tt):
        nxt = (dt + _dt.timedelta(days=1)).strftime("%Y%m%d")
        try:
            la, lo, Un, Vn, ttn = sample(nxt)
            U0, V0, t0 = U[-1], V[-1], tt[-1]; U1, V1, t1 = Un[0], Vn[0], ttn[0]
        except Exception:
            return la, lo, U[-1], V[-1]
    else:
        U0, V0, t0 = U[j-1], V[j-1], tt[j-1]; U1, V1, t1 = U[j], V[j], tt[j]
    w = (tdt - t0) / (t1 - t0)
    w = float(min(max(w, 0.0), 1.0))
    return la, lo, (1-w)*U0 + w*U1, (1-w)*V0 + w*V1

# ----------------------------------------------------------------------------- SMAP soil moisture
_smap_files = None
_smap_crop = None       # (r0,r1,c0,c1, lon_pts, lat_pts) for domain cells
_GRID = None            # target regular grid (LON, LAT 2D)
_soil_cache = {}

def _smap_index():
    global _smap_files
    if _smap_files is None:
        files = sorted(glob.glob(f"{BASE}/smap/*.h5"))
        times = []
        for f in files:
            m = re.search(r"gph_(\d{8})T(\d{6})", f)
            times.append(_dt.datetime.strptime(m.group(1)+m.group(2), "%Y%m%d%H%M%S"))
        _smap_files = (np.array(files), np.array(times))
    return _smap_files

def _target_grid(res=0.08):
    global _GRID
    if _GRID is None:
        lons = np.arange(DOMAIN["W"], DOMAIN["E"]+res, res)
        lats = np.arange(DOMAIN["S"], DOMAIN["N"]+res, res)
        _GRID = (lons, lats, *np.meshgrid(lons, lats))
    return _GRID

def _smap_crop_idx(path):
    global _smap_crop
    if _smap_crop is None:
        with h5py.File(path, "r") as h:
            clat = h["cell_lat"][:]; clon = h["cell_lon"][:]
        mask = ((clon >= DOMAIN["W"]-1) & (clon <= DOMAIN["E"]+1) &
                (clat >= DOMAIN["S"]-1) & (clat <= DOMAIN["N"]+1))
        rows = np.where(mask.any(axis=1))[0]; cols = np.where(mask.any(axis=0))[0]
        r0, r1, c0, c1 = rows.min(), rows.max()+1, cols.min(), cols.max()+1
        _smap_crop = (r0, r1, c0, c1,
                      clon[r0:r1, c0:c1], clat[r0:r1, c0:c1])
    return _smap_crop

def _read_soil(path):
    if path in _soil_cache:
        return _soil_cache[path]
    r0, r1, c0, c1, clon, clat = _smap_crop_idx(path)
    with h5py.File(path, "r") as h:
        sm = h["Geophysical_Data/sm_surface"][r0:r1, c0:c1].astype("f4")
    good = sm > -9000
    lons, lats, LON, LAT = _target_grid()
    grid = griddata((clon[good], clat[good]), sm[good], (LON, LAT), method="linear")
    if len(_soil_cache) > 12:
        _soil_cache.pop(next(iter(_soil_cache)))
    _soil_cache[path] = (lats, lons, grid)
    return lats, lons, grid

def get_soil(dt):
    """Return lat, lon, soil-moisture (m3/m3) on regular domain grid, time-interp."""
    files, times = _smap_index()
    i = int(np.searchsorted(times, dt))
    i = max(1, min(i, len(times)-1))
    t0, t1 = times[i-1], times[i]
    lat, lon, s0 = _read_soil(files[i-1])
    _,   _,   s1 = _read_soil(files[i])
    w = (dt - t0).total_seconds() / max((t1 - t0).total_seconds(), 1)
    w = min(max(w, 0.0), 1.0)
    out = np.where(np.isnan(s0) | np.isnan(s1), np.nan, (1-w)*s0 + w*s1)
    return lat, lon, out

# timeline bounds
def timeline():
    _, it = _imerg_index()
    return it[0], it[-1]

if __name__ == "__main__":
    t = _dt.datetime(2024, 9, 27, 6, 0)
    la, lo, p = get_imerg(t); print("imerg", p.shape, "max", np.nanmax(p))
    la, lo, U, V = get_wind(t); print("wind", U.shape, "spd max", float(np.nanmax(np.hypot(U, V))))
    la, lo, s = get_soil(t); print("soil", s.shape, "range", np.nanmin(s), np.nanmax(s))
    print("timeline", timeline())
