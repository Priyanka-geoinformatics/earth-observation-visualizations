#!/usr/bin/env python3
"""Precision QC for the NISAR L-band interferograms (and a report on the missing
Sentinel-1 C-band products). Answers four questions:

  1. Are the interferograms precise? -> per-pair coherence + UNWRAPPING reliability
     (connectedComponents: component 0 = not reliably unwrapped) + ionosphere screen.
  2. Sentinel-1 coherence map -> does the HyP3/C-band output exist yet?
  3. Coherence of the REFERENCE point -> is the timeseries anchor coherent in every
     pair, and what does scene-median referencing rest on?
  4. Sentinel-1 interferograms / displacement maps -> do they exist yet?

Reads the 5 GUNW files in data/. Writes data/qc_interferograms.json and a figure
figures/fig_qc_coherence.png (coherence + connected-components for the coseismic pair).
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607
REF_LON, REF_LAT = -80.88, 7.42          # timeseries anchor P (from timeseries_real.json)
UTM = 32617
NEAR_KM = 25.0
COH_THRESH = 0.3

G = "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/HH/"

def ll_to_utm(lon, lat):
    from pyproj import Transformer
    return Transformer.from_crs(4326, UTM, always_xy=True).transform(lon, lat)

def nearest_idx(coords, v):
    return int(np.argmin(np.abs(coords - v)))

def patch(arr, r, c, h=1):
    r0, r1 = max(0, r - h), min(arr.shape[0], r + h + 1)
    c0, c1 = max(0, c - h), min(arr.shape[1], c + h + 1)
    return arr[r0:r1, c0:c1]

def qc_pair(path):
    import h5py
    f = h5py.File(path, "r")
    x = f[G + "xCoordinates"][:].astype("float64")
    y = f[G + "yCoordinates"][:].astype("float64")
    coh = f[G + "coherenceMagnitude"][:].astype("float32")
    cc = f[G + "connectedComponents"][:]
    unw = f[G + "unwrappedPhase"][:].astype("float32")
    iono = f[G + "ionospherePhaseScreen"][:].astype("float32")
    f.close()

    coh = np.where(np.isfinite(coh), coh, np.nan)
    # near-fault mask
    ex, ey = ll_to_utm(EPI_LON, EPI_LAT)
    XX, YY = np.meshgrid(x, y)
    d = np.hypot(XX - ex, YY - ey) / 1000.0
    nm = d <= NEAR_KM

    # unwrapping reliability: connectedComponents==0 means not reliably unwrapped.
    # (also masked/zero coherence pixels land in cc==0)
    valid = np.isfinite(coh) & (coh > 0)
    cc0 = (cc == 0)
    n_comp = int(len(np.unique(cc[cc > 0])))
    frac_unwrapped_near = float(np.mean(~cc0[nm]))
    frac_unwrapped_all = float(np.mean(~cc0[valid]))

    # ionosphere screen magnitude -> converted to cm of LOS (lambda/4pi*100)
    K = 0.2439 / (4 * np.pi) * 100.0
    iono_cm = iono * K

    # reference-point coherence (3x3 median around P), across this pair
    rx, ry = ll_to_utm(REF_LON, REF_LAT)
    rc, rr = nearest_idx(x, rx), nearest_idx(y, ry)
    ref_coh = float(np.nanmedian(patch(coh, rr, rc, 1)))
    ref_cc0 = bool(np.any(patch(cc, rr, rc, 1) == 0))
    # epicenter coherence
    ec, er = nearest_idx(x, ex), nearest_idx(y, ey)
    epi_coh = float(np.nanmedian(patch(coh, er, ec, 1)))

    return dict(
        coh_mean_all=float(np.nanmean(coh)),
        coh_mean_near=float(np.nanmean(coh[nm])),
        frac_coherent_near=float(np.nanmean(coh[nm] >= COH_THRESH)),
        frac_coherent_all=float(np.nanmean(coh >= COH_THRESH)),
        n_connected_components=n_comp,
        frac_unwrapped_near=frac_unwrapped_near,
        frac_unwrapped_all=frac_unwrapped_all,
        iono_screen_cm_p2_98=[float(np.nanpercentile(iono_cm, 2)),
                              float(np.nanpercentile(iono_cm, 98))],
        ref_point_coh=ref_coh, ref_point_in_cc0=ref_cc0, epi_coh=epi_coh,
    )

def main():
    os.makedirs(FIGDIR, exist_ok=True)
    files = sorted(glob.glob(os.path.join(DATADIR, "NISAR_L2_*GUNW_*_141_D_085_*.h5")))
    out = {"reference_point_lonlat": [REF_LON, REF_LAT],
           "epicenter_lonlat": [EPI_LON, EPI_LAT],
           "near_km": NEAR_KM, "coh_threshold": COH_THRESH, "pairs": {}}
    cos_arrays = None
    for p in files:
        b = os.path.basename(p)
        # label pair by the two acquisition dates in the name
        toks = [t for t in b.split("_") if t[:8].isdigit() and "T" in t]
        lab = toks[0][:8] + "/" + toks[2][:8] if len(toks) >= 3 else b
        print("[QC]", lab)
        r = qc_pair(p)
        out["pairs"][lab] = r
        print("   coh near=%.3f  coherent-frac near=%.2f  unwrapped near=%.2f  "
              "components=%d  ref-pt coh=%.3f%s  epi coh=%.3f" %
              (r["coh_mean_near"], r["frac_coherent_near"], r["frac_unwrapped_near"],
               r["n_connected_components"], r["ref_point_coh"],
               " (IN cc0!)" if r["ref_point_in_cc0"] else "", r["epi_coh"]))

    # ---- Sentinel-1 pipeline status (questions 2 & 4)
    s1dir = os.path.join(DATADIR, "s1_hyp3")
    s1_files = glob.glob(os.path.join(s1dir, "**", "*.tif"), recursive=True)
    out["sentinel1_pipeline"] = {
        "hyp3_output_dir": s1dir,
        "n_geotiffs_found": len(s1_files),
        "coherence_map_exists": any("corr" in f or "coh" in f for f in s1_files),
        "los_displacement_exists": any("los_disp" in f for f in s1_files),
        "unwrapped_phase_exists": any("unw_phase" in f for f in s1_files),
        "cband_stats_json_exists": os.path.exists(os.path.join(DATADIR, "cband_coherence_stats.json")),
        "status": "NOT RUN - no HyP3 output on disk" if not s1_files else "present",
    }
    print("\n[S1] HyP3 geotiffs found:", len(s1_files),
          "->", out["sentinel1_pipeline"]["status"])

    json.dump(out, open(os.path.join(DATADIR, "qc_interferograms.json"), "w"), indent=2)
    print("\nwrote", os.path.join(DATADIR, "qc_interferograms.json"))

    # ---- figure: coherence + connectedComponents for the coseismic pair
    import h5py
    cos = [p for p in files if "20260927" in os.path.basename(p)][0]
    f = h5py.File(cos, "r")
    x = f[G + "xCoordinates"][:]; y = f[G + "yCoordinates"][:]
    coh = f[G + "coherenceMagnitude"][:].astype("float32")
    cc = f[G + "connectedComponents"][:]
    f.close()
    ex, ey = ll_to_utm(EPI_LON, EPI_LAT); rx, ry = ll_to_utm(REF_LON, REF_LAT)
    ext = [(x[0]-ex)/1000, (x[-1]-ex)/1000, (y[-1]-ey)/1000, (y[0]-ey)/1000]

    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(13, 6), dpi=160)
    im0 = ax[0].imshow(coh, extent=ext, origin="upper", cmap="magma", vmin=0, vmax=1)
    ax[0].set_title("Coherence - coseismic pair 09-27/10-09")
    fig.colorbar(im0, ax=ax[0], shrink=0.8, label="coherence")
    # connected components: show cc==0 (unreliable) vs unwrapped
    im1 = ax[1].imshow((cc == 0).astype(float), extent=ext, origin="upper",
                       cmap="RdYlGn_r", vmin=0, vmax=1)
    ax[1].set_title("Unwrapping reliability\n(red = connectedComponents 0 = NOT unwrapped)")
    fig.colorbar(im1, ax=ax[1], shrink=0.8, label="cc==0")
    for a in ax:
        a.plot(0, 0, "*", ms=16, mfc="#fd0", mec="k", mew=1.2, label="epicenter")
        a.plot((rx-ex)/1000, (ry-ey)/1000, "o", ms=11, mfc="#0ff", mec="k",
               mew=1.2, label="timeseries ref pt P")
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")
        a.legend(loc="lower left", fontsize=8)
    fig.suptitle("NISAR interferogram QC - coherence + unwrapping reliability",
                 fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    o = os.path.join(FIGDIR, "fig_qc_coherence.png")
    fig.savefig(o, bbox_inches="tight"); plt.close(fig)
    print("wrote", o)

if __name__ == "__main__":
    main()
