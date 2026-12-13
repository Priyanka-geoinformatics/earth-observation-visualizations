#!/usr/bin/env python3
"""Sentinel-1 C-band interferometry for the Panama GRSL Letter, via ASF HyP3.

Produces the C-band counterpart of the NISAR L-band field so the two can be
compared: geocoded coherence + unwrapped LOS displacement, plus look vectors
(for 3-D) and incidence/DEM. Processing runs in the cloud (GAMMA, standard
parameters) using your ~/.netrc Earthdata login - no local ISCE/SNAP build.

Pairs (reference = earlier, secondary = later):
  desc   path 11   2026-09-28 / 2026-10-10   <- twin of NISAR desc 141 (ESSENTIAL)
  asc    path 121  2026-10-05 / 2026-10-17   <- C-band 3-D fallback (optional)

Workflow (HyP3 jobs take ~20-60 min each):
  python3 scripts/process_cband.py submit               # submit + watch + download + process
  python3 scripts/process_cband.py submit --no-wait     # just submit, come back later
  python3 scripts/process_cband.py fetch                # download finished jobs + process
  python3 scripts/process_cband.py process              # (re)make figures from downloaded tifs
  python3 scripts/process_cband.py submit --pair desc   # only the essential descending pair

Note: HyP3 pulls the SLCs in the cloud, so the local data/s1_cband download is not
required for this; keep it only if you also want to run ISCE2 locally.
"""
import os, sys, glob, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUTDIR = os.path.join(ROOT, "data", "s1_hyp3")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607      # USGS Mw 7.7 mainshock
HALF_KM = 55.0                          # crop half-width (matches the NISAR figures)
NEAR_KM = 25.0                          # radius of the "near-fault" zone for stats
COH_THRESH = 0.3                        # coherent-pixel threshold

# reference/secondary granules (resolved at runtime; these are the known matches)
# NOTE: only DESCENDING path 113 actually images the epicenter (-80.757, 7.607) AND has
# a pre-event scene. Its 10-05/10-17 pair brackets the 2026-10-09 mainshock. ASCENDING
# path 19 covers the epicenter but only post-event (10-16 only) -> no C-band asc coseismic
# pair exists here. (The earlier paths 11/121 image beside the fault and are unusable.)
PAIRS = {
    "desc": dict(name="panama_cband_desc_p113", direction="DESCENDING", path=113,
                 ref="2026-10-05", sec="2026-10-17"),
}

# --------------------------------------------------------------------- granules
def resolve_granules(spec):
    """Find the exact S1 SLC scene names for a pair by path + dates."""
    import asf_search as asf
    # tight box around the epicenter so we only match scenes that actually image the fault
    wkt = "POLYGON((-80.82 7.55, -80.69 7.55, -80.69 7.66, -80.82 7.66, -80.82 7.55))"
    r = asf.geo_search(platform=[asf.PLATFORM.SENTINEL1], intersectsWith=wkt,
                       start=spec["ref"], end=spec["sec"] + "T23:59:59",
                       processingLevel=[asf.PRODUCT_TYPE.SLC], beamMode=[asf.BEAMMODE.IW])
    by_date = {}
    for s in r:
        p = s.properties
        if p.get("flightDirection") == spec["direction"] and p.get("pathNumber") == spec["path"]:
            by_date.setdefault((p.get("startTime") or "")[:10], p["sceneName"])
    ref = by_date.get(spec["ref"]); sec = by_date.get(spec["sec"])
    if not (ref and sec):
        raise SystemExit("Could not resolve granules for %s (found %s)" % (spec["name"], by_date))
    return ref, sec

# --------------------------------------------------------------------- hyp3 jobs
def hyp3_client():
    from hyp3_sdk import HyP3
    return HyP3()      # uses ~/.netrc Earthdata login

def submit(hyp3, spec):
    ref, sec = resolve_granules(spec)
    print("  submit %s :\n    ref %s\n    sec %s" % (spec["name"], ref, sec))
    batch = hyp3.submit_insar_job(
        ref, sec, name=spec["name"],
        looks="10x2",                       # ~40 m; good coherence, near-fault detail
        include_displacement_maps=True,     # -> LOS + vertical displacement geotiffs
        include_look_vectors=True,          # -> look vectors (for 3-D decomposition)
        include_inc_map=True,
        include_dem=True,
        include_wrapped_phase=True,
        apply_water_mask=True,
    )
    return batch

def download_batch(hyp3, name):
    jobs = hyp3.find_jobs(name=name)
    # watch while ANY job is still pending OR running (not just running)
    if any(not j.complete() for j in jobs):
        jobs = hyp3.watch(jobs)
    dest = os.path.join(OUTDIR, name)
    os.makedirs(dest, exist_ok=True)
    got = []
    for j in jobs:
        if j.succeeded():
            for f in j.download_files(dest):
                got.append(str(f))
                if str(f).endswith(".zip"):
                    import zipfile
                    with zipfile.ZipFile(f) as z:
                        z.extractall(dest)
        elif j.failed():
            print("  JOB FAILED:", name, j.job_id)
    print("  downloaded/extracted for %s -> %s" % (name, dest))
    return dest

# --------------------------------------------------------------------- analysis
def _find(dest, *suffixes):
    for suf in suffixes:
        hits = glob.glob(os.path.join(dest, "**", "*" + suf), recursive=True)
        if hits:
            return sorted(hits)[0]
    return None

def read_crop(tif):
    """Read a geotiff, crop a HALF_KM box around the epicenter. Returns
    (array, extent_lonlat, (row,col) of epicenter, pixel_km)."""
    import rasterio
    from rasterio.warp import transform as rio_transform
    with rasterio.open(tif) as ds:
        # epicenter in raster CRS
        xs, ys = rio_transform("EPSG:4326", ds.crs, [EPI_LON], [EPI_LAT])
        ex, ey = xs[0], ys[0]
        px = abs(ds.transform.a); py = abs(ds.transform.e)         # metres/pixel (UTM)
        half_px_x = int(HALF_KM * 1000 / px); half_px_y = int(HALF_KM * 1000 / py)
        r0, c0 = ds.index(ex, ey)
        r1, r2 = max(0, r0 - half_px_y), min(ds.height, r0 + half_px_y)
        c1, c2 = max(0, c0 - half_px_x), min(ds.width, c0 + half_px_x)
        import rasterio.windows as W
        win = W.Window(c1, r1, c2 - c1, r2 - r1)
        arr = ds.read(1, window=win).astype("float32")
        arr = np.where(arr == 0, np.nan, arr)
        # lon/lat extent of the window corners
        tl = ds.xy(r1, c1); br = ds.xy(r2, c2)
        lons, lats = rio_transform(ds.crs, "EPSG:4326", [tl[0], br[0]], [tl[1], br[1]])
        extent = [lons[0], lons[1], lats[1], lats[0]]
        epi_rc = (r0 - r1, c0 - c1)
        return arr, extent, epi_rc, (px / 1000.0, py / 1000.0)

def near_mask(shape, epi_rc, pxkm):
    yy, xx = np.indices(shape)
    d = np.hypot((yy - epi_rc[0]) * pxkm[1], (xx - epi_rc[1]) * pxkm[0])
    return d <= NEAR_KM

def analyze(name):
    dest = os.path.join(OUTDIR, name)
    coh_tif = _find(dest, "_corr.tif", "_coh.tif", "coherence.tif")
    los_tif = _find(dest, "_los_displacement.tif", "_los_disp.tif")
    unw_tif = _find(dest, "_unw_phase.tif")
    if not coh_tif:
        print("  [%s] no coherence tif found under %s" % (name, dest)); return None
    coh, ext, epi_rc, pxkm = read_crop(coh_tif)
    nm = near_mask(coh.shape, epi_rc, pxkm)
    stats = dict(
        pair=name, coherence_tif=os.path.basename(coh_tif),
        coh_mean_all=float(np.nanmean(coh)),
        coh_mean_nearfault=float(np.nanmean(coh[nm])),
        frac_coherent_all=float(np.nanmean(coh >= COH_THRESH)),
        frac_coherent_nearfault=float(np.nanmean(coh[nm] >= COH_THRESH)),
        near_km=NEAR_KM, coh_threshold=COH_THRESH,
    )
    print("  [%s] near-fault coherence %.3f | coherent frac %.2f (all %.2f)"
          % (name, stats["coh_mean_nearfault"], stats["frac_coherent_nearfault"],
             stats["frac_coherent_all"]))

    # figure: coherence + LOS (cm)
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    los = None
    if los_tif:
        los, _, _, _ = read_crop(los_tif)        # HyP3 LOS displacement in metres
        los = los * 100.0
        los = los - np.nanmedian(los)            # scene-median ref (see STATUS caveat)
    ncol = 2 if los is not None else 1
    fig, axes = plt.subplots(1, ncol, figsize=(6.2 * ncol, 6.0), dpi=160)
    axes = np.atleast_1d(axes)
    im0 = axes[0].imshow(coh, extent=ext, origin="upper", cmap="magma", vmin=0, vmax=1)
    axes[0].plot(EPI_LON, EPI_LAT, "*", ms=16, mfc="#37f", mec="white", mew=1.2)
    axes[0].set_title("Sentinel-1 C-band coherence\n%s" % name)
    fig.colorbar(im0, ax=axes[0], shrink=0.8, label="coherence")
    if los is not None:
        v = np.nanpercentile(np.abs(los), 98)
        im1 = axes[1].imshow(los, extent=ext, origin="upper", cmap="RdBu_r",
                             vmin=-v, vmax=v)
        axes[1].plot(EPI_LON, EPI_LAT, "*", ms=16, mfc="#111", mec="yellow", mew=1.2)
        axes[1].set_title("Sentinel-1 C-band LOS (cm)")
        fig.colorbar(im1, ax=axes[1], shrink=0.8, label="LOS displacement (cm)")
    for a in axes:
        a.set_xlabel("Longitude"); a.set_ylabel("Latitude")
    out = os.path.join(FIGDIR, "cband_%s.png" % name)
    fig.tight_layout(); fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("  wrote", out)
    return stats

# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["submit", "fetch", "process"])
    ap.add_argument("--pair", choices=["desc", "asc", "both"], default="both")
    ap.add_argument("--no-wait", action="store_true", help="submit only; don't watch/download")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)
    names = list(PAIRS.keys()) if args.pair == "both" else [args.pair]
    names = [n for n in names if n in PAIRS]

    if args.action == "submit":
        hyp3 = hyp3_client()
        for k in names:
            submit(hyp3, PAIRS[k])
        print("submitted:", [PAIRS[k]["name"] for k in names])
        if args.no_wait:
            print("Jobs running. Re-run with 'fetch' once they finish (~20-60 min).")
            return
        args.action = "fetch"          # fall through to watch+download

    if args.action == "fetch":
        hyp3 = hyp3_client()
        for k in names:
            download_batch(hyp3, PAIRS[k]["name"])
        args.action = "process"

    if args.action == "process":
        stats = [analyze(PAIRS[k]["name"]) for k in names]
        stats = [s for s in stats if s]
        if stats:
            jpath = os.path.join(ROOT, "data", "cband_coherence_stats.json")
            json.dump(stats, open(jpath, "w"), indent=2)
            print("wrote", jpath)

if __name__ == "__main__":
    main()
