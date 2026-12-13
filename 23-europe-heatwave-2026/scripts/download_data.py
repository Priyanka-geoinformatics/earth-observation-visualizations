"""Download MERRA-2 hourly single-level (T2M, U10M, V10M) for the heatwave window.

M2T1NXSLV files are global daily tavg1 (24 hourly records). We keep them whole and
read T2M / U10M / V10M per timestep in eh_data.py.
"""
import sys, time, earthaccess
sys.path.insert(0, "/Users/priyankashukla/Documents/miscellaneous/europe_heatwave_2026/scripts")
import config as C

earthaccess.login(strategy="netrc")
res = earthaccess.search_data(short_name=C.MERRA_SHORT, version=C.MERRA_VER,
                              temporal=C.TEMPORAL)
print(f"[{C.MERRA_SHORT}] {len(res)} granules -> {C.MERRA_DIR}", flush=True)
t0 = time.time()
files = earthaccess.download(res, C.MERRA_DIR)
print(f"[{C.MERRA_SHORT}] DONE {len(files)} files in {time.time()-t0:.0f}s", flush=True)
print("DOWNLOAD COMPLETE", flush=True)
