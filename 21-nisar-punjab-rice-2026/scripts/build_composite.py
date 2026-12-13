#!/usr/bin/env python
"""NISAR GCOV false-color seasonal composite over a Punjab rice tile.

Recreates the look of NASA's "Maize Triangle" image:
  R = HH backscatter (co-pol, surface) ....... unvegetated / bare -> red
  G = HV backscatter (cross-pol, volume) ..... vegetation       -> green
  B = temporal change of HV over the season .. rapid change      -> blue

Reads a SMALL geocoded window from each GCOV granule by authenticated
byte-range (earthaccess), so nothing large is downloaded. One descending
track/frame (135/073) -> every date shares the same UTM grid.

  python -u -I scripts/build_composite.py            # full res (stride 1)
  python -u -I scripts/build_composite.py --stride 4 # quick low-res preview
"""
import os, sys, time, argparse, json
import numpy as np
import h5py, earthaccess, asf_search as asf
from pyproj import Transformer

# ---- CONFIG ---------------------------------------------------------------
CENTER_LON, CENTER_LAT = 74.45, 30.70   # Faridkot-Moga rice belt (inside swath)
TILE_KM   = 10.0                         # square tile side (small, fast)
TRACK, FRAME, DIREC = "135", "073", "D"  # one grid across all dates
POL = "DHDH"  # dual-pol 10 m only -> uniform grid (QPDH is 20 m, excluded)
BBOX_WKT = "POLYGON((74.6 29.9, 76.3 29.9, 76.3 31.3, 74.6 31.3, 74.6 29.9))"
START, END = "2026-09-10T00:00:00Z", "2026-11-15T23:59:59Z"
GRID = "/science/LSAR/GCOV/grids/frequencyA"
HERE = os.path.dirname(__file__)
FIGDIR = os.path.join(HERE, "..", "figures")
DATADIR = os.path.join(HERE, "..", "data")
# ---------------------------------------------------------------------------


def stack_granules():
    r = asf.geo_search(platform="NISAR", intersectsWith=BBOX_WKT,
                       start=START, end=END, maxResults=2000)
    keep = {}
    for g in r:
        n = g.properties.get("fileID", "")
        if "GCOV" not in n:
            continue
        p = n.split("_")
        if len(p) < 11:
            continue
        if not (p[5] == TRACK and p[6] == DIREC and p[7] == FRAME
                and p[10] == "A" and p[9] == POL):
            continue
        date = next((t[:8] for t in p if t.startswith("2026") and "T" in t), None)
        tier = p[2]
        url = g.properties.get("url")
        if date and url and (date not in keep or (keep[date][0] == "UR" and tier == "PR")):
            keep[date] = (tier, url)
    return [(d, keep[d][1]) for d in sorted(keep)]


def read_window(h5, r0, r1, c0, c1, stride):
    g = h5[GRID]
    hh = g["HHHH"][r0:r1:stride, c0:c1:stride]
    hv = g["HVHV"][r0:r1:stride, c0:c1:stride]
    msk = g["mask"][r0:r1:stride, c0:c1:stride]
    return hh, hv, msk


def to_db(a):
    a = np.where((a > 0) & np.isfinite(a), a, np.nan)
    return 10.0 * np.log10(a)


def stretch(a, lo=2, hi=98):
    v = a[np.isfinite(a)]
    if v.size == 0:
        return np.zeros_like(a)
    p0, p1 = np.nanpercentile(v, [lo, hi])
    out = (a - p0) / (p1 - p0 + 1e-9)
    return np.clip(out, 0, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stride", type=int, default=1)
    args = ap.parse_args()
    os.makedirs(FIGDIR, exist_ok=True)
    os.makedirs(DATADIR, exist_ok=True)

    def log(*a):
        print(*a); sys.stdout.flush()

    stack = stack_granules()
    log(f"stack: {len(stack)} dates:", ", ".join(d for d, _ in stack))

    earthaccess.login(strategy="netrc")
    fs = earthaccess.get_fsspec_https_session()

    hh_list, hv_list, dates = [], [], []
    extent = None
    gridsig = None
    half = TILE_KM * 1000 / 2
    for i, (date, url) in enumerate(stack):
        t = time.time()
        h5 = h5py.File(fs.open(url, block_size=1024 * 1024), "r")
        g = h5[GRID]
        epsg = int(g["projection"][()])
        x = g["xCoordinates"][:]; y = g["yCoordinates"][:]
        sig = (len(x), len(y), round(float(x[0])), round(float(y[0])))
        if gridsig is None:
            gridsig = sig
        elif sig != gridsig:
            log(f"  WARN grid mismatch {date}: {sig} vs {gridsig}")
        if extent is None:
            tr = Transformer.from_crs(4326, epsg, always_xy=True)
            X0, Y0 = tr.transform(CENTER_LON, CENTER_LAT)
            px = abs(float(x[1] - x[0]))                    # pixel size (m)
            npix = int(round(TILE_KM * 1000 / px))
            cc = int(np.argmin(np.abs(x - X0)))
            rc = int(np.argmin(np.abs(y - Y0)))
            c0 = max(0, cc - npix // 2); c1 = min(len(x), cc + npix // 2)
            r0 = max(0, rc - npix // 2); r1 = min(len(y), rc + npix // 2)
            extent = [x[c0], x[c1 - 1], y[r1 - 1], y[r0]]   # L,R,B,T (m)
            epsg0 = epsg
            log(f"window rows {r0}:{r1} cols {c0}:{c1} "
                f"({(c1-c0)}x{(r1-r0)} px) EPSG {epsg}")
        hh, hv, msk = read_window(h5, r0, r1, c0, c1, args.stride)
        # validity: positive finite backscatter (probe: HH>0 -> 100% valid)
        hhdb = to_db(hh); hvdb = to_db(hv)
        hh_list.append(hhdb); hv_list.append(hvdb); dates.append(date)
        log(f"  [{i+1}/{len(stack)}] {date}  {time.time()-t:4.1f}s  "
            f"valid {np.isfinite(hvdb).mean():.2f}")
        h5.close()

    HH = np.stack(hh_list); HV = np.stack(hv_list)
    hh_mean = np.nanmean(HH, 0)
    hv_mean = np.nanmean(HV, 0)
    hv_chg = np.nanstd(HV, 0)           # rate-of-change proxy

    R = stretch(hh_mean); G = stretch(hv_mean); B = stretch(hv_chg)
    rgb = np.dstack([R, G, B])
    rgb = np.where(np.isfinite(rgb), rgb, 0)

    tag = f"s{args.stride}"
    np.savez_compressed(os.path.join(DATADIR, f"tile_{tag}.npz"),
                        hh_mean=hh_mean, hv_mean=hv_mean, hv_chg=hv_chg,
                        hh_stack=HH.astype(np.float32),
                        hv_stack=HV.astype(np.float32),
                        extent=np.array(extent), epsg=epsg0,
                        dates=np.array(dates))
    log("saved arrays ->", os.path.join(DATADIR, f"tile_{tag}.npz"))
    # quick raw PNG (polish in render step)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.imsave(os.path.join(FIGDIR, f"quicklook_{tag}.png"),
               np.flipud(rgb) if extent[2] > extent[3] else rgb)
    log("saved quicklook ->", os.path.join(FIGDIR, f"quicklook_{tag}.png"))


if __name__ == "__main__":
    main()
