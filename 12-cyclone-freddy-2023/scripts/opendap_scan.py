"""Scan every GPM 2A-DPR overpass of Freddy for the one that best CENTERS the eye
in the 49-ray swath, using OPeNDAP to fetch ONLY the geolocation (~3 MB/granule
via DAP4 constraint) instead of the 764 MB granules.

Run with:  python -I scripts/opendap_scan.py
"""
import csv, datetime as dt, subprocess, tempfile, os
import numpy as np
import earthaccess, h5py

TRACK = "data/track/freddy_track.csv"
CK = "/tmp/urs_cookies"
OPENDAP = "https://gpm1.gesdisc.eosdis.nasa.gov/opendap/GPM_L2/GPM_2ADPR.07"
STEP_H, WIN_H = 12, 4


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


def fname_time(gid):
    # 2A.GPM.DPR.V9-20211125.YYYYMMDD-SHHMMSS-EHHMMSS.ORBIT.V07A.HDF5
    core = gid.split(".")[4]
    d = core.split("-")[0]
    s = core.split("-S")[1][:6]
    return dt.datetime.strptime(d + s, "%Y%m%d%H%M%S")


def fetch_geo(gid):
    t0 = fname_time(gid)
    doy = t0.timetuple().tm_yday
    url = (f"{OPENDAP}/{t0:%Y}/{doy:03d}/{gid}.dap.nc4"
           f"?dap4.ce=/FS_Latitude;/FS_Longitude")
    with tempfile.NamedTemporaryFile(suffix=".nc4", delete=False) as tf:
        tmp = tf.name
    r = subprocess.run(["curl", "-s", "-n", "-L", "-c", CK, "-b", CK,
                        "--max-time", "120", "-o", tmp, url])
    if r.returncode != 0 or os.path.getsize(tmp) < 10000:
        os.unlink(tmp); return None, None
    try:
        with h5py.File(tmp, "r") as h:
            lat = h["FS_Latitude"][:]; lon = h["FS_Longitude"][:]
        return lat, lon
    except Exception:
        return None, None
    finally:
        os.unlink(tmp)


def main():
    earthaccess.login(strategy="netrc")
    t, lat, lon, vmax = load_track()
    seen = {}
    ts = t[0]
    while ts <= t[-1]:
        clat = interp(ts, t, lat); clon = interp(ts, t, lon)
        res = earthaccess.search_data(short_name="GPM_2ADPR", version="07",
                                      temporal=(ts - dt.timedelta(hours=WIN_H), ts + dt.timedelta(hours=WIN_H)),
                                      bounding_box=(clon-2.5, clat-2.5, clon+2.5, clat+2.5))
        for g in res:
            gid = g["umm"]["DataGranule"]["Identifiers"][0]["Identifier"]
            seen[gid] = True
        ts += dt.timedelta(hours=STEP_H)
    print(f"{len(seen)} unique overpasses; fetching geolocation via OPeNDAP...")

    scored = []
    for n, gid in enumerate(sorted(seen), 1):
        gt = fname_time(gid)
        glat, glon = fetch_geo(gid)
        if glat is None:
            print(f"  [{n}/{len(seen)}] {gt:%m-%d %H:%M}  geo fetch failed"); continue
        clat = interp(gt, t, lat); clon = interp(gt, t, lon); sv = interp(gt, t, vmax)
        d = (glat - clat) ** 2 + (glon - clon) ** 2
        i, j = np.unravel_index(np.argmin(d), d.shape)
        mind = np.sqrt(d[i, j]) * 111.0
        # centered = eye near middle ray (24) AND close to a footprint
        centered = (24 - abs(j - 24)) / 24.0            # 1 at center ray, 0 at edge
        close = max(0.0, 1 - mind / 150.0)
        score = centered * close * (0.5 + 0.5 * sv / 140.0)
        scored.append((score, mind, j, sv, gt, i, gid))
        tag = "GOOD" if (mind < 90 and 10 <= j <= 38) else ""
        print(f"  [{n}/{len(seen)}] {gt:%m-%d %H:%M}  eye {mind:5.0f} km  ray {j:2d}/48  vmax {sv:3.0f}  {tag}")

    scored.sort(reverse=True)
    print("\n=== TOP eye-centered overpasses ===")
    for score, mind, j, sv, gt, i, gid in scored[:6]:
        print(f"  {gt:%Y-%m-%d %H:%M}  eye {mind:.0f} km  ray {j}/48  vmax {sv:.0f}  score {score:.2f}  {gid}")
    if scored and scored[0][1] < 110:
        best = scored[0]
        with open("data/dpr/BEST_GID.txt", "w") as f:
            f.write(best[6] + "\n")
        print(f"\nWINNER -> {best[6]}  (wrote data/dpr/BEST_GID.txt)")
    else:
        print("\nno well-centered pass found")


if __name__ == "__main__":
    main()
