"""Download GEOS-CF 550 nm aerosol optical depth (daily 06:30 UTC) for ASIA-AQ 2024,
globally at 0.25 deg, from NCCS OPeNDAP. Collection xgc_tavg_1hr_g1440x721_x1.

Produces TWO datasets from one pass:
  dust/data/dust_global_2024.npz  -> aod550_dust (dust aerosol optical depth)
  aod/data/aod_global_2024.npz    -> AOD = dust + sulfate + organic carbon + black carbon

RESILIENT: resumes from a checkpoint saved every few days, so a server stall/kill
never loses progress. A .dodsrc in the run dir sets HTTP.TIMEOUT so hung reads error
and retry instead of hanging forever.

Run from the project dir (so .dodsrc is picked up):
  cd asia-aq-2024-dust && conda run -n melissa_viz python -I -u scripts/download_aerosols.py
"""
import os, time, threading
import numpy as np
import xarray as xr


def timed_read(ds, sp, i, timeout=18):
    """Read one slice in a daemon thread; if it hangs past `timeout`, abandon it
    (the stuck C read leaks but won't block) and raise so the caller reopens+retries."""
    box = {}
    def worker():
        try: box["v"] = ds[sp].isel(time=i).values.astype("float32")
        except Exception as e: box["e"] = e
    t = threading.Thread(target=worker, daemon=True); t.start(); t.join(timeout)
    if t.is_alive():
        raise TimeoutError(f"read hung >{timeout}s")
    if "e" in box:
        raise box["e"]
    return box["v"]

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MISC = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
CKPT = os.path.join(DATA, "aerosol_partial.npz")
DUST_OUT = os.path.join(DATA, "dust_global_2024.npz")
AOD_OUT = os.path.join(MISC, "asia-aq-2024-aod", "data", "aod_global_2024.npz")
os.makedirs(os.path.dirname(AOD_OUT), exist_ok=True)

URL = "https://opendap.nccs.nasa.gov/dods/gmao/geos-cf/assim/xgc_tavg_1hr_g1440x721_x1"
SPECIES = ["aod550_dust", "aod550_sulfate", "aod550_oc", "aod550_bc"]  # dropped sea salt for speed
BASE_IDX = 53334; NDAYS = 60; HOUR_STRIDE = 24


def _open_once(timeout=40):
    box = {}
    def worker():
        try: box["v"] = xr.open_dataset(URL, decode_times=True)
        except Exception as e: box["e"] = e
    t = threading.Thread(target=worker, daemon=True); t.start(); t.join(timeout)
    if t.is_alive(): raise TimeoutError("open hung")
    if "e" in box: raise box["e"]
    return box["v"]


def open_ds():
    for attempt in range(12):
        try:
            return _open_once()
        except Exception as e:
            print(f"  open retry {attempt}: {e}", flush=True); time.sleep(4 + 4 * attempt)
    raise RuntimeError("could not open dataset")


def main():
    ds = open_ds()
    lat = ds.lat.values.astype("float32"); lon = ds.lon.values.astype("float32")
    idxs = BASE_IDX + HOUR_STRIDE * np.arange(NDAYS)

    if os.path.exists(CKPT):
        z = np.load(CKPT)
        dust = z["dust"].copy(); total = z["total"].copy(); done = int(z["done"])
        print(f"resuming from checkpoint: {done}/{NDAYS} days done", flush=True)
    else:
        dust = np.zeros((NDAYS, lat.size, lon.size), "float32")
        total = np.zeros((NDAYS, lat.size, lon.size), "float32")
        done = 0

    t0 = time.time()
    for k in range(done, NDAYS):
        i = int(idxs[k])
        for sp in SPECIES:
            for attempt in range(12):
                try:
                    sl = timed_read(ds, sp, i); break
                except Exception as e:
                    print(f"  retry {attempt} {sp} day {k}: {e}", flush=True)
                    time.sleep(2 + 2 * attempt)
                    try: ds = open_ds()
                    except Exception: pass
            else:
                raise RuntimeError(f"failed {sp} day {k}")
            sl = np.where(sl < 1e14, sl, 0.0)
            total[k] += sl
            if sp == "aod550_dust":
                dust[k] = sl
        print(f"  day {k+1}/{NDAYS}  dust max {dust[k].max():.2f}  AOD max {total[k].max():.2f}  "
              f"({time.time()-t0:.0f}s)", flush=True)
        if (k + 1) % 3 == 0 or k == NDAYS - 1:
            np.savez(CKPT, dust=dust, total=total, done=k + 1, lat=lat, lon=lon)

    times = np.array([f"day{k}" for k in range(NDAYS)])
    np.savez_compressed(DUST_OUT, dust=dust, lat=lat, lon=lon, times=times)
    np.savez_compressed(AOD_OUT, aod=total, lat=lat, lon=lon, times=times)
    if os.path.exists(CKPT):
        os.remove(CKPT)
    print("SAVED", DUST_OUT, "and", AOD_OUT, dust.shape, flush=True)


if __name__ == "__main__":
    main()
