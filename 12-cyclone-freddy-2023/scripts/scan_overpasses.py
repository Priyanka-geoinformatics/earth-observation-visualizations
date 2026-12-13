"""Cheaply score candidate GPM 2A-DPR overpasses for Freddy by reading ONLY the
geolocation + near-surface precip remotely (earthaccess.open -> h5py over https,
byte-range reads), without downloading the 764 MB granules. Picks the pass that
best centers the eye in the 49-ray swath with strong precip.

Run with:  python -I scripts/scan_overpasses.py
"""
import csv, datetime as dt
import numpy as np
import earthaccess, h5py

TRACK = "data/track/freddy_track.csv"
# strong candidates from find_overpass.py (label, tight temporal window)
CANDS = [
    ("2023-02-18 02:32", dt.datetime(2023, 2, 18, 1), dt.datetime(2023, 2, 18, 4)),
    ("2023-02-20 02:20", dt.datetime(2023, 2, 20, 1), dt.datetime(2023, 2, 20, 4)),
    ("2023-02-21 03:00", dt.datetime(2023, 2, 21, 2), dt.datetime(2023, 2, 21, 4)),
    ("2023-03-11 10:26", dt.datetime(2023, 3, 11, 9), dt.datetime(2023, 3, 11, 12)),
]


def load_track():
    rows = list(csv.DictReader(open(TRACK)))
    t = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
    lat = np.array([float(r["lat"]) for r in rows]); lon = np.array([float(r["lon"]) for r in rows])
    return t, lat, lon


def center_at(ts, t, lat, lon):
    te = np.array([(x - dt.datetime(2023, 1, 1)).total_seconds() for x in t])
    e = (ts - dt.datetime(2023, 1, 1)).total_seconds()
    return float(np.interp(e, te, lat)), float(np.interp(e, te, lon))


def main():
    earthaccess.login(strategy="netrc")
    t, lat, lon = load_track()
    print(f"{'target (UTC)':18s} {'eye->nearest':>12s} {'ray':>6s} {'maxP mm/h':>9s}  verdict")
    for label, w0, w1 in CANDS:
        clat, clon = center_at(w0 + (w1 - w0) / 2, t, lat, lon)
        res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                      temporal=(w0, w1), bounding_box=(clon-3, clat-3, clon+3, clat+3))
        if not res:
            print(f"{label:18s}  no granule"); continue
        try:
            fo = earthaccess.open(res[:1])[0]
            with h5py.File(fo, "r") as h:
                glat = h["FS/Latitude"][:]; glon = h["FS/Longitude"][:]
                psurf = h["FS/SLV/precipRateNearSurface"][:]
        except Exception as e:
            print(f"{label:18s}  open failed: {e.__class__.__name__}"); continue
        d = (glat - clat) ** 2 + (glon - clon) ** 2
        i, j = np.unravel_index(np.argmin(d), d.shape)
        mind = np.sqrt(d[i, j]) * 111.0
        near = d < (1.5 ** 2)
        maxp = np.nanmax(np.where(near, psurf, np.nan)) if near.any() else float("nan")
        # ray 24 = swath center (0..48); good coverage = eye near center ray & close
        good = mind < 110 and 8 <= j <= 40
        print(f"{label:18s} {mind:8.0f} km {j:4d}/48 {maxp:9.1f}  "
              f"{'GOOD — eye in swath' if good else 'edge/miss'}")


if __name__ == "__main__":
    main()
