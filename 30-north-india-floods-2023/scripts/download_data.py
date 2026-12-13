"""Download MERRA-2 (T2M, U10M, V10M) + GPM IMERG Final daily rain for the window.

Needs a working Earthdata Login in ~/.netrc (machine urs.earthdata.nasa.gov).
If this fails with 'invalid_credentials', refresh the password at
https://urs.earthdata.nasa.gov/ and update ~/.netrc, then re-run.
"""
import sys, time, earthaccess
import config as C

earthaccess.login(strategy="netrc")

for short, ver, dest in [(C.MERRA_SHORT, C.MERRA_VER, C.MERRA_DIR),
                         (C.IMERG_SHORT, C.IMERG_VER, C.IMERG_DIR)]:
    res = earthaccess.search_data(short_name=short, version=ver, temporal=C.TEMPORAL)
    print(f"[{short}] {len(res)} granules -> {dest}", flush=True)
    t0 = time.time()
    files = earthaccess.download(res, dest)
    print(f"[{short}] DONE {len(files)} files in {time.time()-t0:.0f}s", flush=True)

print("DOWNLOAD COMPLETE", flush=True)
