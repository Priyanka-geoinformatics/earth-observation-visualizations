import earthaccess, sys, time

earthaccess.login(strategy="netrc")
BASE = "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene/data"
bbox = (-95, 24, -76, 40)
tspan = ("2024-09-24", "2024-09-29")

jobs = [
    ("GPM_3IMERGHH", "07",     f"{BASE}/imerg",  True),   # half-hourly precip
    ("M2T1NXSLV",    "5.12.4", f"{BASE}/merra2", True),   # hourly 10m winds (daily files)
    ("SPL4SMGP",     "008",    f"{BASE}/smap",   False),  # 3-hourly soil moisture (global, no bbox)
]

for sn, ver, out, use_bbox in jobs:
    kw = dict(short_name=sn, version=ver, temporal=tspan)
    if use_bbox:
        kw["bounding_box"] = bbox
    res = earthaccess.search_data(**kw)
    print(f"[{sn}] {len(res)} granules -> {out}", flush=True)
    t0 = time.time()
    files = earthaccess.download(res, out)
    print(f"[{sn}] DONE {len(files)} files in {time.time()-t0:.0f}s", flush=True)

print("ALL DOWNLOADS COMPLETE", flush=True)
