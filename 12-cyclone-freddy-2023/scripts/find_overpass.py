"""Find GPM 2A-DPR overpasses that caught Cyclone Freddy's center, around a set
of candidate times (near peak intensity and landfalls). Uses earthaccess + the
parsed track to rank granules by how close the swath passed to the storm center.

Run with:  python -I scripts/find_overpass.py
"""
import csv, datetime as dt
import numpy as np
import earthaccess

TRACK = "data/track/freddy_track.csv"
# windows to search (storm is intense / making landfall)
WINDOWS = [
    ("peak", dt.datetime(2023, 2, 18, 0), dt.datetime(2023, 2, 21, 0)),
    ("mada1", dt.datetime(2023, 2, 21, 0), dt.datetime(2023, 2, 22, 12)),
    ("moz1", dt.datetime(2023, 2, 24, 0), dt.datetime(2023, 2, 25, 12)),
    ("moz2", dt.datetime(2023, 3, 11, 0), dt.datetime(2023, 3, 12, 12)),
]


def load_track():
    rows = list(csv.DictReader(open(TRACK)))
    t = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    vmax = np.array([float(r["vmax_kt"]) for r in rows])
    return t, lat, lon, vmax


def center_at(ts, t, lat, lon, vmax):
    te = np.array([(x - dt.datetime(2023, 1, 1)).total_seconds() for x in t])
    e = (ts - dt.datetime(2023, 1, 1)).total_seconds()
    return (float(np.interp(e, te, lat)), float(np.interp(e, te, lon)),
            float(np.interp(e, te, vmax)))


def main():
    earthaccess.login(strategy="netrc")
    t, lat, lon, vmax = load_track()
    print(f"{'window':8s} {'granule time (UTC)':20s} {'storm ctr':>16s} {'vmax':>5s}  granule")
    for name, w0, w1 in WINDOWS:
        clat, clon, _ = center_at(w0 + (w1 - w0) / 2, t, lat, lon, vmax)
        bbox = (clon - 3, clat - 3, clon + 3, clat + 3)
        res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                      temporal=(w0, w1), bounding_box=bbox)
        for g in res:
            try:
                umm = g["umm"]
                tt = umm["TemporalExtent"]["RangeDateTime"]
                gstart = dt.datetime.strptime(tt["BeginningDateTime"][:19], "%Y-%m-%dT%H:%M:%S")
                gend = dt.datetime.strptime(tt["EndingDateTime"][:19], "%Y-%m-%dT%H:%M:%S")
                gmid = gstart + (gend - gstart) / 2
                slat, slon, svmax = center_at(gmid, t, lat, lon, vmax)
                name_ = umm["DataGranule"]["Identifiers"][0]["Identifier"]
            except Exception as e:
                continue
            print(f"{name:8s} {gmid:%Y-%m-%d %H:%M}      ({slat:6.1f},{slon:6.1f})  {svmax:4.0f}  {name_}")
    print("\n(each row = a 2ADPR granule whose swath box overlapped the storm; "
          "download one and verify the eye is in-swath)")


if __name__ == "__main__":
    main()
