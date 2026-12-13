"""Download candidate GPM 2A-DPR overpasses of Freddy in priority order, verify
the eye is centered in the 49-ray swath, and KEEP the first good one (deleting
misses to save space). Writes the winner path to data/dpr/BEST.txt.

Run with:  python -I scripts/pick_overpass.py
"""
import os, csv, datetime as dt
import numpy as np
import earthaccess, h5py

TRACK = "data/track/freddy_track.csv"
OUTDIR = "data/dpr"
# priority: near-peak first, then the Mozambique landfall (storytelling)
CANDS = [
    ("2023-02-20 peak",     dt.datetime(2023, 2, 20, 1), dt.datetime(2023, 2, 20, 4)),
    ("2023-02-18 intensify", dt.datetime(2023, 2, 18, 1), dt.datetime(2023, 2, 18, 4)),
    ("2023-03-11 Moz landfall", dt.datetime(2023, 3, 11, 9), dt.datetime(2023, 3, 11, 12)),
    ("2023-02-21 Mada",     dt.datetime(2023, 2, 21, 2), dt.datetime(2023, 2, 21, 4)),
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


def verify(path, clat, clon):
    with h5py.File(path, "r") as h:
        glat = h["FS/Latitude"][:]; glon = h["FS/Longitude"][:]
        psurf = h["FS/SLV/precipRateNearSurface"][:]
    d = (glat - clat) ** 2 + (glon - clon) ** 2
    i, j = np.unravel_index(np.argmin(d), d.shape)
    mind = np.sqrt(d[i, j]) * 111.0
    near = d < (1.5 ** 2)
    maxp = float(np.nanmax(np.where(near, psurf, np.nan))) if near.any() else float("nan")
    good = mind < 110 and 8 <= j <= 40
    return good, mind, j, maxp, (i, j)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    earthaccess.login(strategy="netrc")
    t, lat, lon = load_track()
    best = None
    for label, w0, w1 in CANDS:
        clat, clon = center_at(w0 + (w1 - w0) / 2, t, lat, lon)
        res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                      temporal=(w0, w1), bounding_box=(clon-3, clat-3, clon+3, clat+3))
        if not res:
            print(f"{label}: no granule"); continue
        paths = earthaccess.download(res[:1], OUTDIR)
        path = paths[0]
        good, mind, j, maxp, idx = verify(path, clat, clon)
        print(f"{label}: eye {mind:.0f} km from nearest fp, ray {j}/48, maxP {maxp:.0f} mm/h "
              f"-> {'GOOD' if good else 'edge/miss'}  [{os.path.basename(path)}]")
        if good:
            best = (path, clat, clon, idx)
            print(f"WINNER: {os.path.basename(path)}")
            break
        else:
            os.remove(path)   # free the 764 MB miss
    if best:
        with open(f"{OUTDIR}/BEST.txt", "w") as f:
            f.write(f"{best[0]}\n{best[1]:.3f} {best[2]:.3f}\n{best[3][0]} {best[3][1]}\n")
        print("wrote data/dpr/BEST.txt")
    else:
        print("no good overpass among candidates — widen the search")


if __name__ == "__main__":
    main()
