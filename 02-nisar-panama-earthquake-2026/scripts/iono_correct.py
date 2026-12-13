#!/usr/bin/env python3
"""Ionosphere correction of the NISAR coseismic LOS.

NISAR GUNW ships a split-spectrum ionospherePhaseScreen (radians, same grid as
unwrappedPhase). L-band is strongly dispersive, so this screen is large here
(median ~-98 cm LOS, ~62 cm spatial range over the near-fault). The near-constant
part is absorbed by phase referencing; the SPATIALLY-VARYING part is a real
deformation-field error that referencing does NOT remove.

Corrected phase = unwrappedPhase - ionospherePhaseScreen, then LOS = phase*lambda/4pi.
Both raw and corrected fields are referenced to the stable far-field point R before comparison,
so the reported difference is the referencing-independent (spatial) iono impact.
Only coherent + reliably-unwrapped pixels (coh>=0.3 & connectedComponents>0) are used.

Pixel offsets (GOFF) are amplitude cross-correlation -> ionosphere-insensitive, so the
offset_horizontal result is unaffected; this matters for the phase LOS, timeseries and
the 2.5-D decomposition.

Output: figures/fig_iono_correction.png , data/iono_correction_stats.json
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607
REF_LON, REF_LAT = -80.9014, 7.2973      # stable far-field reference R (common to all figures)
UTM = 32617
HALF_KM = 55.0
NEAR_KM = 25.0
COH_MIN = 0.3
WL = 0.2439
K = WL / (4 * np.pi) * 100.0
G = "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/HH/"
COS = os.path.join(DATADIR, "NISAR_L2_*GUNW_031_141_D_085*2000*20260927*20261009*.h5")


def ll_to_utm(lon, lat):
    from pyproj import Transformer
    return Transformer.from_crs(4326, UTM, always_xy=True).transform(lon, lat)


def ref_value(field, x, y, lon, lat, rel):
    """Median of field in a 5x5 window around (lon,lat), reliable pixels only."""
    ux, uy = ll_to_utm(lon, lat)
    c = int(np.argmin(np.abs(x - ux))); r = int(np.argmin(np.abs(y - uy)))
    sl = (slice(max(0, r - 2), r + 3), slice(max(0, c - 2), c + 3))
    w = field[sl]; m = rel[sl]
    return float(np.nanmedian(w[m])) if m.any() else np.nan


def main():
    import h5py
    os.makedirs(FIGDIR, exist_ok=True)
    path = sorted(glob.glob(COS))[0]
    print("[iono]", os.path.basename(path))
    f = h5py.File(path, "r")
    x = f[G + "xCoordinates"][:].astype("float64")
    y = f[G + "yCoordinates"][:].astype("float64")
    unw = f[G + "unwrappedPhase"][:].astype("float32")
    iono = f[G + "ionospherePhaseScreen"][:].astype("float32")
    unc = f[G + "ionospherePhaseScreenUncertainty"][:].astype("float32")
    coh = f[G + "coherenceMagnitude"][:].astype("float32")
    cc = f[G + "connectedComponents"][:]
    f.close()

    rel = (coh >= COH_MIN) & (cc > 0) & np.isfinite(unw) & np.isfinite(iono)
    los_raw = np.where(rel, unw * K, np.nan)
    los_cor = np.where(rel, (unw - iono) * K, np.nan)
    iono_cm = np.where(rel, iono * K, np.nan)

    # reference both to R (stable far-field; within the reliable mask)
    rr = ref_value(los_raw, x, y, REF_LON, REF_LAT, rel)
    rc = ref_value(los_cor, x, y, REF_LON, REF_LAT, rel)
    los_raw -= rr
    los_cor -= rc
    diff = los_cor - los_raw          # = -(iono - iono_at_P)*K : spatial iono impact

    ex, ey = ll_to_utm(EPI_LON, EPI_LAT)
    XX, YY = np.meshgrid(x, y)
    dkm = np.hypot(XX - ex, YY - ey) / 1000.0
    near = rel & (dkm <= NEAR_KM)

    stats = {
        "wavelength_m": WL, "coh_min": COH_MIN, "near_km": NEAR_KM,
        "n_reliable_near": int(near.sum()),
        "iono_screen_cm_near_p2_50_98": [float(np.percentile(iono_cm[near], q)) for q in (2, 50, 98)],
        "iono_uncertainty_cm_near_median": float(np.nanmedian(unc[near] * K)),
        "los_raw_ref_cm_near_p2_50_98": [float(np.nanpercentile(los_raw[near], q)) for q in (2, 50, 98)],
        "los_cor_ref_cm_near_p2_50_98": [float(np.nanpercentile(los_cor[near], q)) for q in (2, 50, 98)],
        "iono_spatial_impact_cm_near_p2_98_absmax": [
            float(np.nanpercentile(diff[near], 2)), float(np.nanpercentile(diff[near], 98)),
            float(np.nanmax(np.abs(diff[near])))],
        "note": ("near-constant part of the screen is absorbed by referencing to R; "
                 "the spatial impact is the real deformation-field error. Offsets/GOFF "
                 "are ionosphere-insensitive and unaffected."),
    }
    json.dump(stats, open(os.path.join(DATADIR, "iono_correction_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---- figure: raw LOS, corrected LOS, spatial iono impact (cropped +-HALF_KM)
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [(x[0] - ex) / 1000, (x[-1] - ex) / 1000, (y[-1] - ey) / 1000, (y[0] - ey) / 1000]
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 6.0), dpi=160)
    v = np.nanpercentile(np.abs(np.concatenate([los_raw[near], los_cor[near]])), 98)

    def pan(a, arr, title, cmap, vmax, lab):
        im = a.imshow(arr, extent=ext, origin="upper", cmap=cmap, vmin=-vmax, vmax=vmax)
        a.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
        a.plot((ll_to_utm(REF_LON, REF_LAT)[0] - ex) / 1000,
               (ll_to_utm(REF_LON, REF_LAT)[1] - ey) / 1000, "o", ms=10,
               mfc="#0ff", mec="k", mew=1.2)
        a.set_xlim(-HALF_KM, HALF_KM); a.set_ylim(-HALF_KM, HALF_KM)
        a.set_title(title); fig.colorbar(im, ax=a, shrink=0.8, label=lab)
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")

    pan(ax[0], los_raw, "LOS raw (ref: R)", "RdBu_r", v, "LOS (cm)")
    pan(ax[1], los_cor, "LOS iono-corrected (ref: R)", "RdBu_r", v, "LOS (cm)")
    dv = np.nanpercentile(np.abs(diff[near]), 98)
    pan(ax[2], diff, "Ionosphere impact (corrected - raw)", "PuOr_r", dv, "Delta LOS (cm)")
    fig.suptitle("NISAR coseismic LOS - ionosphere correction (09-27/10-09, path 141)\n"
                 "coherent + reliably-unwrapped pixels only; referenced to R (cyan)",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIGDIR, "fig_iono_correction.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)
    print("wrote", os.path.join(DATADIR, "iono_correction_stats.json"))


if __name__ == "__main__":
    main()
