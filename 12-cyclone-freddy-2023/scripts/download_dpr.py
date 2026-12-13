"""Download one GPM 2A-DPR overpass granule for Freddy and verify the storm eye
is inside the radar swath (bbox overlap alone doesn't guarantee it).

Run with:  python -I scripts/download_dpr.py [GRANULE_DATESTAMP]
  default target = the near-peak 2023-02-19 overpass.
"""
import os, sys, csv, datetime as dt
import numpy as np
import earthaccess
import h5py

TRACK = "data/track/freddy_track.csv"
OUTDIR = "data/dpr"
# (label, search window, approx granule mid-time for storm-center lookup)
TARGET = sys.argv[1] if len(sys.argv) > 1 else "20230219"
WINDOWS = {
    "20230218": (dt.datetime(2023, 2, 18, 1), dt.datetime(2023, 2, 18, 4)),
    "20230219": (dt.datetime(2023, 2, 19, 13), dt.datetime(2023, 2, 19, 15)),
    "20230220": (dt.datetime(2023, 2, 20, 1), dt.datetime(2023, 2, 20, 4)),
    "20230311": (dt.datetime(2023, 3, 11, 9), dt.datetime(2023, 3, 11, 12)),
}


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
    os.makedirs(OUTDIR, exist_ok=True)
    earthaccess.login(strategy="netrc")
    w0, w1 = WINDOWS[TARGET]
    t, lat, lon = load_track()
    clat, clon = center_at(w0 + (w1 - w0) / 2, t, lat, lon)
    res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                  temporal=(w0, w1), bounding_box=(clon-3, clat-3, clon+3, clat+3))
    print(f"{len(res)} granule(s) found for {TARGET}; downloading first")
    paths = earthaccess.download(res[:1], OUTDIR)
    path = paths[0]
    print("downloaded:", path, f"({os.path.getsize(path)/1e6:.0f} MB)")

    with h5py.File(path, "r") as h:
        glat = h["FS/Latitude"][:]; glon = h["FS/Longitude"][:]
        psurf = h["FS/SLV/precipRateNearSurface"][:]
        pr = h["FS/SLV/precipRate"]
        print("FS precipRate 3D shape:", pr.shape, " (nscan, nray, nbin)")
    # nearest footprint to storm center
    d = (glat - clat) ** 2 + (glon - clon) ** 2
    i, j = np.unravel_index(np.argmin(d), d.shape)
    mind = np.sqrt(d[i, j]) * 111.0
    print(f"storm center ({clat:.2f},{clon:.2f})  nearest footprint ({glat[i,j]:.2f},{glon[i,j]:.2f})"
          f"  dist {mind:.0f} km  ray {j}/{glat.shape[1]}")
    # how much rain near the eye region (within ~1.5 deg)
    near = d < (1.5 ** 2)
    print(f"footprints within 1.5deg: {near.sum()}, surface precip max there: {np.nanmax(np.where(near, psurf, np.nan)):.1f} mm/hr")
    print("EYE IN SWATH" if mind < 120 else "EYE NEAR/OUTSIDE SWATH EDGE — try another date")


if __name__ == "__main__":
    main()
