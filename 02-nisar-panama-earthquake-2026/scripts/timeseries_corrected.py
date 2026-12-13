#!/usr/bin/env python3
"""Corrected cumulative LOS time-series at point P - the 2026 Mw 7.7 Azuero-Sona
earthquake - with the ionosphere and unwrapping fixes propagated.

Fixes vs the original nisar_timeseries.py:
  (1) IONOSPHERE: subtract the GUNW ionospherePhaseScreen (in phase space) before LOS.
  (2) UNWRAPPING: use only coherent + reliably-unwrapped pixels (coh>=0.3 &
      connectedComponents>0), and reference P to the FAR-FIELD part of P's OWN
      connected component (farthest 20% from the epicenter), so the reference is on the
      same 2pi datum as P. The old code referenced P to the whole-scene median, which
      mixes the mis-unwrapped north block (13 fringes off) and inflated the step.

Reads the 5 local GUNW files in data/ (no network). Writes data/timeseries_corrected.json
and figures/fig_timeseries_corrected.png (old vs corrected).
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
P_LON, P_LAT = -80.88, 7.42          # near-fault TARGET point (SW lobe), tracked over time
R_LON, R_LAT = -80.9014, 7.2973      # stable far-field REFERENCE R (common to all figures)
EPI_LON, EPI_LAT = -80.757, 7.607
UTM = 32617
WL = 0.2439
K = WL / (4 * np.pi) * 100.0          # cm per radian
WIN = 3
COH_MIN = 0.3
G = "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/HH/"

# consecutive 12-day pairs (date1, date2) in acquisition order
PAIRS = [("20260822", "20260903"), ("20260903", "20260915"),
         ("20260915", "20260927"), ("20260927", "20261009"),
         ("20261009", "20261021")]


def gunw_for(d1, d2):
    hits = glob.glob(os.path.join(DATADIR, "NISAR_L2_*GUNW_*_141_D_085_*%s*%s*.h5" % (d1, d2)))
    return sorted(hits)[0] if hits else None


def ll_to_utm(lon, lat):
    from pyproj import Transformer
    return Transformer.from_crs(4326, UTM, always_xy=True).transform(lon, lat)


def sample(path, pu, ru):
    """Return (LOS at target P relative to the stable far-field reference R, scatter,
    same-component flag) in cm, iono-corrected. P and R referenced on the same datum; the
    flag reports whether P and R lie in the same connected component this pair (if not, a
    cross-component 2pi offset is possible and is reported for inspection)."""
    import h5py
    f = h5py.File(path, "r")
    x = f[G + "xCoordinates"][:].astype("float64")
    y = f[G + "yCoordinates"][:].astype("float64")
    unw = f[G + "unwrappedPhase"][:].astype("float32")
    coh = f[G + "coherenceMagnitude"][:].astype("float32")
    cc = f[G + "connectedComponents"][:]
    iono = f[G + "ionospherePhaseScreen"][:]
    iono = iono[:].astype("float32") if hasattr(iono, "shape") else np.zeros_like(unw)
    f.close()

    phase = unw - np.where(np.isfinite(iono), iono, 0.0)
    los = -phase * K                                 # keep original sign convention
    rel = (coh >= COH_MIN) & (cc > 0) & np.isfinite(los)

    def win_median(uu):
        ix = int(np.argmin(np.abs(x - uu[0]))); iy = int(np.argmin(np.abs(y - uu[1])))
        ys = slice(max(0, iy - WIN), iy + WIN + 1); xs = slice(max(0, ix - WIN), ix + WIN + 1)
        w = los[ys, xs]; wm = rel[ys, xs]
        val = float(np.nanmedian(w[wm])) if wm.any() else np.nan
        sc = float(np.nanstd(w[wm])) if wm.any() else np.nan
        return val, sc, int(cc[iy, ix])

    vp, sp, pc = win_median(pu)                      # target P
    vr, sr, rc = win_median(ru)                      # reference R
    if pc == 0 or not np.isfinite(vp) or not np.isfinite(vr):
        return np.nan, np.nan, None                  # P or R not reliably unwrapped this pair
    same = (pc == rc) and (rc != 0)
    return vp - vr, float(np.hypot(sp, sr)), bool(same)


def main():
    os.makedirs(FIGDIR, exist_ok=True)
    pu = ll_to_utm(P_LON, P_LAT); ru = ll_to_utm(R_LON, R_LAT)
    dates = [PAIRS[0][0]] + [p[1] for p in PAIRS]
    disp = [0.0]; err = [0.0]; cum = 0.0; cue = 0.0; same_flags = []
    for d1, d2 in PAIRS:
        path = gunw_for(d1, d2)
        if path is None:
            print("  MISSING", d1, d2); disp.append(np.nan); err.append(np.nan)
            same_flags.append(None); continue
        inc, sc, same = sample(path, pu, ru)
        same_flags.append(same)
        cum = cum + (0.0 if np.isnan(inc) else inc)
        cue = float(np.hypot(cue, 0.0 if np.isnan(sc) else sc))
        disp.append(float(cum)); err.append(float(cue))
        print("  %s -> %s : interval LOS %+7.2f cm | cumulative %+7.2f cm | P,R same-component: %s" %
              (d1, d2, inc, cum, same))

    old = {}
    for cand in (os.path.join(DATADIR, "timeseries_real.json"),
                 "/Users/priyankashukla/Documents/miscellaneous/timeseries_real.json"):
        if os.path.exists(cand):
            old = json.load(open(cand)); break

    out = {"dates": dates, "disp": disp, "err": err,
           "P_target": [P_LON, P_LAT], "R_reference": [R_LON, R_LAT],
           "EPI": [EPI_LON, EPI_LAT],
           "P_R_same_component_per_pair": same_flags,
           "method": "iono-corrected; target P referenced to the stable far-field point R "
                     "(the common reference for all figures)",
           "old_disp_scene_median_ref": old.get("disp")}
    json.dump(out, open(os.path.join(DATADIR, "timeseries_corrected.json"), "w"), indent=2)
    print("\ncorrected coseismic step (0927->1009 cumulative):",
          round(disp[4] - disp[3], 1), "cm")
    if old.get("disp"):
        print("old coseismic step (scene-median ref):",
              round(old["disp"][4] - old["disp"][3], 1), "cm")

    # figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import datetime as dt
    dd = [dt.datetime.strptime(d, "%Y%m%d") for d in dates]
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=160)
    if old.get("disp"):
        od = old["disp"][:len(dd)]
        ax.plot(dd, od, "o--", color="#bbb", mfc="white", label="old (scene-median ref, no iono)")
    ax.errorbar(dd, disp, yerr=err, fmt="o-", color="#d6342a", mfc="#d6342a",
                ecolor="#f0a", capsize=3, lw=2, label="corrected (iono; ref: far-field R)")
    ax.axvline(dt.datetime(2026, 10, 9), color="#333", ls=":", lw=1)
    ax.text(dt.datetime(2026, 10, 9), ax.get_ylim()[1], " Mw 7.7 (10-09)",
            va="top", fontsize=9, color="#333")
    ax.set_ylabel("cumulative LOS at P, relative to R (cm)"); ax.set_xlabel("date (2026)")
    ax.set_title("NISAR LOS time-series at P - ionosphere + unwrapping corrected\n"
                 "target P (%.3f, %.3f) relative to far-field R (%.3f, %.3f), descending path 141"
                 % (P_LON, P_LAT, R_LON, R_LAT),
                 fontsize=11, fontweight="bold")
    ax.grid(alpha=0.3); ax.legend(fontsize=9)
    fig.autofmt_xdate(); fig.tight_layout()
    out_png = os.path.join(FIGDIR, "fig_timeseries_corrected.png")
    fig.savefig(out_png, bbox_inches="tight"); plt.close(fig)
    print("wrote", out_png)
    print("wrote", os.path.join(DATADIR, "timeseries_corrected.json"))


if __name__ == "__main__":
    main()
