"""Generic resilient GEOS-CF surface-field downloader for an event window.
Edit the CONFIG block per event. Daily fields at a fixed UTC hour, global 0.25 deg.

Resumable (checkpoint every 3 days) with a thread-based read timeout so a hung
OPeNDAP read becomes a retry instead of stalling forever.

Run from the project dir: conda run -n melissa_viz python -I -u scripts/download_event.py
"""
import os, time, threading
import numpy as np
import xarray as xr

# ---------------- CONFIG (edit per event) ----------------
VAR = "co"                  # GEOS-CF aqc variable
KEY = "co"                  # npz key the renderer reads
SCALE = 1e9                 # mol/mol -> ppbv
START = "2025-06-01T19:30"  # first field, UTC (afternoon over central Canada)
NDAYS = 35
OUT_NAME = "field_global.npz"
# ---------------------------------------------------------

URL = "https://opendap.nccs.nasa.gov/dods/gmao/geos-cf/assim/aqc_tavg_1hr_g1440x721_v1"
BASE = np.datetime64("2018-01-01T00:30")
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, OUT_NAME)
CKPT = os.path.join(DATA, "_partial.npz")


def open_ds():
    for a in range(10):
        try: return xr.open_dataset(URL, decode_times=False)
        except Exception as e:
            print(f"  open retry {a}: {e}", flush=True); time.sleep(5 + 5 * a)
    raise RuntimeError("open failed")


def timed_read(ds, i, timeout=35):
    box = {}
    def worker():
        try: box["v"] = ds[VAR].isel(time=i, lev=0).values.astype("float32")
        except Exception as e: box["e"] = e
    t = threading.Thread(target=worker, daemon=True); t.start(); t.join(timeout)
    if t.is_alive(): raise TimeoutError(f"hung >{timeout}s")
    if "e" in box: raise box["e"]
    return box["v"]


def main():
    idx0 = int((np.datetime64(START) - BASE) / np.timedelta64(1, "h"))
    idxs = idx0 + 24 * np.arange(NDAYS)
    ds = open_ds()
    lat = ds["lat"].values.astype("float32"); lon = ds["lon"].values.astype("float32")
    print(f"{VAR} start idx {idx0} ({START}) ndays {NDAYS}", flush=True)

    if os.path.exists(CKPT):
        z = np.load(CKPT); arr = z["arr"].copy(); done = int(z["done"])
        print(f"resuming from day {done}/{NDAYS}", flush=True)
    else:
        arr = np.zeros((NDAYS, lat.size, lon.size), "float32"); done = 0

    t0 = time.time()
    for k in range(done, NDAYS):
        i = int(idxs[k])
        for a in range(12):
            try: sl = timed_read(ds, i); break
            except Exception as e:
                print(f"  retry {a} day {k}: {e}", flush=True)
                time.sleep(2 + 2 * a)
                try: ds = open_ds()
                except Exception: pass
        else:
            raise RuntimeError(f"failed day {k}")
        sl = np.where(sl < 1e14, sl, np.nan) * SCALE
        arr[k] = sl
        v = sl[np.isfinite(sl)]
        print(f"  day {k+1}/{NDAYS}  min {np.nanmin(v):.1f} max {np.nanmax(v):.1f}  ({time.time()-t0:.0f}s)", flush=True)
        if (k + 1) % 3 == 0 or k == NDAYS - 1:
            np.savez(CKPT, arr=arr, done=k + 1)

    np.savez_compressed(OUT, **{KEY: arr}, lat=lat, lon=lon)
    if os.path.exists(CKPT): os.remove(CKPT)
    print("SAVED", OUT, arr.shape, flush=True)


if __name__ == "__main__":
    main()
