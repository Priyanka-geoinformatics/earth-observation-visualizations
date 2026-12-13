"""Download IMERG Late-Run half-hourly precipitation for the Santiago AR window.

Uses earthaccess + the existing Earthdata ~/.netrc login. Files are global HDF5;
we keep them whole and crop per-frame in sa_data.py.
"""
import sys, time, earthaccess
sys.path.insert(0, "/Users/priyankashukla/Documents/miscellaneous/santiago_ar_2026/scripts")
import config as C

earthaccess.login(strategy="netrc")

kw = dict(short_name=C.IMERG_SHORT, version=C.IMERG_VER, temporal=C.TEMPORAL,
          bounding_box=(C.DOMAIN["W"], C.DOMAIN["S"], C.DOMAIN["E"], C.DOMAIN["N"]))
res = earthaccess.search_data(**kw)
print(f"[{C.IMERG_SHORT}] {len(res)} granules -> {C.IMERG_DIR}", flush=True)

t0 = time.time()
files = earthaccess.download(res, C.IMERG_DIR)
print(f"[{C.IMERG_SHORT}] DONE {len(files)} files in {time.time()-t0:.0f}s", flush=True)
print("DOWNLOAD COMPLETE", flush=True)
