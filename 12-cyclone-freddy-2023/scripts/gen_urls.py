"""Generate GPM IMERG Late-run half-hourly granule URLs for the Cyclone Freddy
window (2023). Freddy is a 38-day storm, so at full half-hourly cadence that is
~1800 frames. CADENCE_MIN lets us subsample (default 180 min = 3-hourly) to keep
the data volume and video length sane for a first pass; set to 30 for full res.

Run with:  python -I scripts/gen_urls.py
"""
import datetime, os

START = datetime.datetime(2023, 2, 4, 0, 0)
END = datetime.datetime(2023, 3, 15, 0, 0)
CADENCE_MIN = 180                      # 30 = every granule; 180 = every 3h
BASE = "https://gpm1.gesdisc.eosdis.nasa.gov/data/GPM_L3/GPM_3IMERGHHL.07/2023"
OUT = "data/imerg/urls.txt"

os.makedirs("data/imerg", exist_ok=True)
t = START
n = 0
with open(OUT, "w") as f:
    while t <= END:
        doy = t.timetuple().tm_yday
        mod = t.hour * 60 + t.minute
        e = t + datetime.timedelta(minutes=29, seconds=59)
        fn = (f"3B-HHR-L.MS.MRG.3IMERG.{t:%Y%m%d}-S{t:%H%M}00-"
              f"E{e:%H%M%S}.{mod:04d}.V07B.HDF5")
        f.write(f"{BASE}/{doy:03d}/{fn}\n")
        t += datetime.timedelta(minutes=CADENCE_MIN)
        n += 1
print(f"wrote {n} urls to {OUT}  (cadence {CADENCE_MIN} min, {START:%Y-%m-%d} .. {END:%Y-%m-%d})")
