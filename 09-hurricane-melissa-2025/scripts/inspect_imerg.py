import sys, glob, h5py, numpy as np

files = sorted(glob.glob("data/imerg/*.HDF5"))
fn = files[0]
print("inspecting:", fn.split("/")[-1])
with h5py.File(fn, "r") as h:
    g = h["Grid"]
    print("Grid vars:", [k for k in g.keys()])
    p = g["precipitation"]
    print("precipitation shape", p.shape, "dtype", p.dtype)
    for a in ("units", "_FillValue", "CodeMissingValue"):
        if a in p.attrs:
            print("  attr", a, p.attrs[a])
    lon = g["lon"][:]; lat = g["lat"][:]
    print("lon", lon.shape, round(float(lon.min()), 2), round(float(lon.max()), 2),
          "step", round(float(lon[1] - lon[0]), 3))
    print("lat", lat.shape, round(float(lat.min()), 2), round(float(lat.max()), 2))
    arr = p[0]
    print("precip[0] shape:", arr.shape)
    valid = arr[arr > 0]
    print("nonzero cells:", int(valid.size),
          "max mm/hr:", round(float(valid.max()), 1) if valid.size else 0)
    # Caribbean box index test: lon -90..-64, lat 8..26
    ilon = np.where((lon >= -90) & (lon <= -64))[0]
    ilat = np.where((lat >= 8) & (lat <= 26))[0]
    print("caribbean subset shape (lon x lat):", ilon.size, "x", ilat.size)
