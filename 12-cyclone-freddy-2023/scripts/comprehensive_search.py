"""Find the GPM 2A-DPR overpass that best CENTERS Freddy's eye in the swath,
across the whole storm life, using only CMR metadata (swath-boundary polygons) —
no granule downloads. Ranks passes by how far inside the swath the eye sits
(centered = far from both long edges) weighted by storm intensity.

Run with:  python -I scripts/comprehensive_search.py
"""
import csv, datetime as dt
import numpy as np
import earthaccess
from shapely.geometry import Polygon, Point

TRACK = "data/track/freddy_track.csv"
STEP_H = 12           # scan the track every 12 h
WIN_H = 4             # +/- temporal window per step


def load_track():
    rows = list(csv.DictReader(open(TRACK)))
    t = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
    lat = np.array([float(r["lat"]) for r in rows]); lon = np.array([float(r["lon"]) for r in rows])
    vmax = np.array([float(r["vmax_kt"]) for r in rows])
    return t, lat, lon, vmax


def interp(ts, t, y):
    te = np.array([(x - dt.datetime(2023, 1, 1)).total_seconds() for x in t])
    e = (ts - dt.datetime(2023, 1, 1)).total_seconds()
    return float(np.interp(e, te, y))


def gtime(umm):
    tt = umm["TemporalExtent"]["RangeDateTime"]
    s = dt.datetime.strptime(tt["BeginningDateTime"][:19], "%Y-%m-%dT%H:%M:%S")
    e = dt.datetime.strptime(tt["EndingDateTime"][:19], "%Y-%m-%dT%H:%M:%S")
    return s + (e - s) / 2


def polygon(umm):
    try:
        gp = umm["SpatialExtent"]["HorizontalSpatialDomain"]["Geometry"]["GPolygons"][0]
        pts = gp["Boundary"]["Points"]
        return Polygon([(p["Longitude"], p["Latitude"]) for p in pts])
    except Exception:
        return None


def main():
    earthaccess.login(strategy="netrc")
    t, lat, lon, vmax = load_track()
    seen = {}
    ts = t[0]
    while ts <= t[-1]:
        clat = interp(ts, t, lat); clon = interp(ts, t, lon)
        res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                      temporal=(ts - dt.timedelta(hours=WIN_H),
                                                ts + dt.timedelta(hours=WIN_H)),
                                      bounding_box=(clon-2.5, clat-2.5, clon+2.5, clat+2.5))
        for g in res:
            umm = g["umm"]
            gid = umm["DataGranule"]["Identifiers"][0]["Identifier"]
            if gid in seen:
                continue
            seen[gid] = (umm, g)
        ts += dt.timedelta(hours=STEP_H)

    scored = []
    for gid, (umm, g) in seen.items():
        poly = polygon(umm)
        if poly is None:
            continue
        gm = gtime(umm)
        slat = interp(gm, t, lat); slon = interp(gm, t, lon); sv = interp(gm, t, vmax)
        eye = Point(slon, slat)
        if not poly.contains(eye):
            continue
        # distance (deg) from eye to swath boundary; larger => more centered
        inside = eye.distance(poly.exterior)
        scored.append((inside, sv, gm, gid, slat, slon))

    scored.sort(key=lambda r: (r[0] * 0.9 + (r[1] / 140.0)), reverse=True)
    print(f"{len(seen)} unique overpasses; eye inside swath for {len(scored)} of them")
    print(f"\n{'centered(deg)':13s} {'vmax':>5s} {'time UTC':17s} {'eye':>15s}  granule")
    for inside, sv, gm, gid, slat, slon in scored[:12]:
        print(f"{inside:11.2f}   {sv:4.0f}  {gm:%Y-%m-%d %H:%M}  ({slat:6.1f},{slon:6.1f})  {gid}")
    if scored:
        best = scored[0]
        print(f"\nBEST centered pass: {best[3]}  ({best[2]:%Y-%m-%d %H:%M}, vmax {best[1]:.0f} kt, "
              f"eye {best[0]:.2f} deg inside swath ~ {best[0]*111:.0f} km from edge)")


if __name__ == "__main__":
    main()
