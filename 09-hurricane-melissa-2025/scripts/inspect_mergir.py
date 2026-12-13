import h5py, numpy as np
fn = "/tmp/merg_test.nc4"
with h5py.File(fn, "r") as h:
    print("vars:", list(h.keys()))
    for k in h.keys():
        try:
            print(" ", k, h[k].shape, h[k].dtype)
        except Exception:
            pass
    tb = h["Tb"]
    print("Tb attrs:", dict(tb.attrs))
    lat = h["lat"][:]; lon = h["lon"][:]
    print("lat", lat.shape, round(float(lat.min()),2), round(float(lat.max()),2))
    print("lon", lon.shape, round(float(lon.min()),2), round(float(lon.max()),2),
          "step", round(float(lon[1]-lon[0]),4))
    t = h["time"][:]
    print("time", t.shape, t[:])
    arr = tb[0]
    v = arr[np.isfinite(arr)]
    print("Tb[0] shape", arr.shape, "min/max K", round(float(v.min()),1), round(float(v.max()),1))
