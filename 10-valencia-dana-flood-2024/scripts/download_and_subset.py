"""Download MERRA-2 M2I3NVASM daily files for the Valencia DANA window and subset
to GLOBAL coverage (downsampled) over the lowest ~20 km of model levels, keeping
QL (cloud liquid water) + QI (cloud ice) + H (layer height). Saves one compact
.npz for the globe volume render.

Run:  conda run -n melissa_viz python -I -u scripts/download_and_subset.py
Auth: ~/.netrc must hold the urs.earthdata.nasa.gov machine entry.
"""
import os, sys, subprocess, datetime as dt
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
CK = "/tmp/urs_cookies"
os.makedirs(DATA, exist_ok=True)

DAYS = [dt.date(2024, 10, d) for d in (27, 28, 29, 30, 31)]
STRIDE = 2                 # horizontal downsample (0.5->1.0 lat, 0.625->1.25 lon)
LEV0 = 36                  # model level (1=TOA, 72=surface); 36 ~ 18-20 km
KEEP_BIG = True            # keep daily nc4 files (plenty of disk)

BASE = "https://data.gesdisc.earthdata.nasa.gov/data/MERRA2/M2I3NVASM.5.12.4"


def fetch(d):
    fn = f"MERRA2_400.inst3_3d_asm_Nv.{d:%Y%m%d}.nc4"
    dest = os.path.join(DATA, fn)
    if os.path.exists(dest) and os.path.getsize(dest) > 2_000_000_000:
        print("have", fn, flush=True); return dest
    url = f"{BASE}/{d:%Y}/{d:%m}/{fn}"
    print("GET", fn, flush=True)
    r = subprocess.run(["curl", "-s", "-n", "-L", "-c", CK, "-b", CK,
                        "--retry", "3", "-o", dest, url])
    if r.returncode != 0 or not os.path.exists(dest) or os.path.getsize(dest) < 2_000_000_000:
        print("FAIL", fn); sys.exit(1)
    print("  ->", os.path.getsize(dest) // 1_000_000, "MB", flush=True)
    return dest


def main():
    qls, qis, hs, times = [], [], [], []
    lat = lon = lev = None
    for d in DAYS:
        path = fetch(d)
        ds = xr.open_dataset(path)
        sub = ds.isel(lev=slice(LEV0 - 1, 72),
                      lat=slice(None, None, STRIDE),
                      lon=slice(None, None, STRIDE))
        qls.append(sub["QL"].values.astype("float32"))
        qis.append(sub["QI"].values.astype("float32"))
        hs.append(sub["H"].values.astype("float32"))
        times += [np.datetime64(t) for t in sub["time"].values]
        lat = sub["lat"].values; lon = sub["lon"].values; lev = sub["lev"].values
        ds.close()
        print(f"  subset {d}: QL{sub['QL'].shape}", flush=True)
        if not KEEP_BIG:
            os.remove(path)

    QL = np.concatenate(qls, 0)   # (T, Z, Y, X)
    QI = np.concatenate(qis, 0)
    H = np.concatenate(hs, 0)
    times = np.array(times)
    out = os.path.join(DATA, "dana_qlqi_global.npz")
    np.savez_compressed(out, QL=QL, QI=QI, H=H, lat=lat, lon=lon, lev=lev,
                        time=times.astype("datetime64[s]").astype("int64"))
    print("SAVED", out, "QL", QL.shape, "times", len(times), flush=True)


if __name__ == "__main__":
    main()
