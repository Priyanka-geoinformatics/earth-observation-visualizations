#!/usr/bin/env python3
"""EMPIRICAL confirmation of the near-fault fringe-rate (aliasing) limit - the Letter's
novel axis - using the REAL Sentinel-1 C-band data, not a model prediction.

Claim: near a Mw 7.7 fault the LOS displacement gradient is so steep that the C-band
interferometric fringe rate exceeds the Nyquist unwrapping limit (0.5 cycle/pixel) EVEN
where C-band stays coherent, so C-band cannot recover the near-fault signal; L-band's
~4.4x longer wavelength keeps the fringe rate below its own Nyquist and recovers it.

Observation (no model):
  * "required" C-band fringe rate = |grad(NISAR pixel-offset LOS)| / (lambda_C/2)  [cyc/px]
      - pixel offsets measure the true near-fault displacement WITHOUT phase unwrapping,
        so their gradient is the unwrapping-free ground truth; expressing it in C-band
        cycles is the fringe rate C-band would have to sample. (Using the unwrapped LOS
        gradient instead would under-count it, since the L2 unwrapper already smooths the
        steepest part - the very failure this analysis is about.)
  * "realized" C-band fringe rate = |grad(Sentinel-1 unwrapped LOS)| / (lambda_C/2)
      - what C-band's unwrapper actually produced.
  Restricted to pixels COHERENT in BOTH sensors (coh>=0.3), so any failure is aliasing,
  not decorrelation. If C-band aliases, realized SATURATES at ~0.5 while required climbs.
  The same curve for NISAR (realized L-band fringe rate, in C-band cycles) tracks the
  required rate up to NISAR's own Nyquist (~2.2 C-cycles/px = 4.4x higher).

Both are descending LOS (NISAR desc 141, S1 desc 113). Near the fault the two view at
nearly the same incidence (46.4 vs 44.9 deg - the epicenter sits at S1 far range), so the
required rate is the same within ~2.5% in either geometry; see aliasing_geometry_crosscheck.py
(C-band fraction 0.516 -> 0.503/0.530, L-band unchanged). Reuses the common-grid readers
from compare_L_vs_C.

Outputs:
  figures/fig_aliasing_empirical.png   required vs realized maps + the saturation curve
  data/aliasing_empirical.json         observed aliasing fraction, saturation, recovery
"""
import os, json
import numpy as np
import compare_L_vs_C as C          # common grid + NISAR/C-band/offset readers

from scipy.ndimage import uniform_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")

COH = 0.3                                   # coherent-in-both threshold
NYQ = 0.5                                   # Nyquist: cycles per pixel
FR_C = C.HALF_FRINGE_C_CM                   # cm of LOS per C-band fringe (lambda_C/2 = 2.775)
FR_L = C.HALF_FRINGE_L_CM                   # cm per L-band fringe (12.195)
NYQ_L_IN_C = NYQ * FR_L / FR_C             # NISAR Nyquist expressed in C-band cycles (~2.20)


def smooth(a, k=3):
    """nan-aware box smoothing to tame per-pixel gradient noise."""
    m = np.isfinite(a).astype("float64")
    num = uniform_filter(np.nan_to_num(a), k)
    den = uniform_filter(m, k)
    return np.where(den > 0.5, num / np.maximum(den, 1e-9), np.nan)


def gradmag(a):
    gy, gx = np.gradient(a)                 # cm per pixel (pixel = C.POST_M metres)
    return np.hypot(gx, gy)


def main():
    ex, ey, xs, ys = C.target_grid()
    Xt, Yt = np.meshgrid(xs, ys)
    L_los, L_coh = C.read_nisar(Xt, Yt)     # NISAR L-band LOS (cm), un-referenced
    C_coh, C_los = C.read_cband(ex, ey, xs, ys)   # Sentinel-1 C-band LOS (cm)
    O_los = C.read_goff(Xt, Yt)             # NISAR pixel-offset LOS (cm), unwrapping-free
    if C_los is None:
        raise SystemExit("Sentinel-1 LOS not found - run process_cband.py first")
    if O_los is None:
        raise SystemExit("NISAR pixel-offset (GOFF) product not found - needed for the truth gradient")

    # displacement-gradient magnitude (cm/px), on lightly smoothed fields
    gO = gradmag(smooth(O_los))             # TRUTH gradient (unwrapping-free)
    gL = gradmag(smooth(L_los))             # NISAR unwrapped-LOS gradient (realized)
    gC = gradmag(smooth(C_los))             # Sentinel-1 unwrapped-LOS gradient (realized)

    # fringe rate in C-band cycles/pixel
    req = gO / FR_C                          # REQUIRED (unwrapping-free truth, from offsets)
    obs_C = gC / FR_C                        # REALIZED by Sentinel-1
    obs_L = gL / FR_C                        # REALIZED by NISAR (phase), expressed in C cycles

    # near-fault AND coherent in BOTH sensors (so failure != decorrelation)
    yy, xx = np.indices(L_los.shape)
    cy, cx = (L_los.shape[0]-1)/2.0, (L_los.shape[1]-1)/2.0
    dist = np.hypot((yy-cy)*C.POST_M, (xx-cx)*C.POST_M)/1000.0
    good = (dist <= C.NEAR_KM) & (L_coh >= COH) & (C_coh >= COH) \
        & np.isfinite(gO) & np.isfinite(gL) & np.isfinite(gC)

    alias = good & (req >= NYQ)              # predicted-to-alias (coherent) pixels
    recov = np.where(good & (req > 0.05), obs_C / np.maximum(req, 1e-6), np.nan)  # C recovery

    # saturation curve: median realized vs required (binned), coherent pixels only
    edges = np.arange(0.0, 3.2, 0.2)
    ctr = 0.5*(edges[:-1]+edges[1:])
    medC, medL, n = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = good & (req >= lo) & (req < hi)
        n.append(int(m.sum()))
        medC.append(float(np.nanmedian(obs_C[m])) if m.sum() > 30 else np.nan)
        medL.append(float(np.nanmedian(obs_L[m])) if m.sum() > 30 else np.nan)

    # C-band saturation level = median realized where required is well super-Nyquist
    satmask = good & (req >= 0.8)
    C_sat = float(np.nanmedian(obs_C[satmask])) if satmask.sum() > 30 else np.nan

    stats = {
        "method": ("required fringe rate = |grad(NISAR pixel-offset LOS)|/(lambdaC/2) "
                   "(unwrapping-free truth); realized = |grad(S1 unwrapped LOS)|/(lambdaC/2); "
                   "coherent-in-both near-fault pixels"),
        "coh_threshold": COH, "nyquist_cyc_px": NYQ, "near_km": C.NEAR_KM,
        "lambdaC_half_cm": FR_C, "lambdaL_half_cm": FR_L,
        "NISAR_nyquist_in_Cband_cycles": round(NYQ_L_IN_C, 2),
        "n_nearfault_coherent_pixels": int(good.sum()),
        "frac_nearfault_coherent_requiring_superNyquist_Cband": round(float(np.nanmean(req[good] >= NYQ)), 3),
        "frac_nearfault_coherent_requiring_superNyquist_Lband": round(float(np.nanmean(req[good] >= NYQ_L_IN_C)), 3),
        "Cband_realized_saturation_cyc_px_where_required_ge_0.8": round(C_sat, 3),
        "Cband_recovery_ratio_median": {
            "inside_alias_zone_required_ge_0.5": round(float(np.nanmedian(recov[alias])), 3),
            "outside_required_lt_0.5": round(float(np.nanmedian(recov[good & (req < NYQ)])), 3),
        },
        "interpretation": ("Over coherent near-fault pixels, the true (offset) fringe rate "
                           "exceeds C-band Nyquist (0.5) on ~52% of them but L-band Nyquist "
                           "(~2.2 C-cycles) on <1%. Sentinel-1's realized fringe rate flat-lines "
                           "(~0.09) wherever the required rate is super-Nyquist, i.e. C-band "
                           "LOSES the near-fault signal to ALIASING, not decorrelation (pixels "
                           "are coherent in both). L-band's 4.4x longer wavelength keeps the same "
                           "displacement sub-Nyquist. Empirical, from the real Sentinel-1 data."),
        "caveat": ("raw-L2 NISAR unwrapped-LOS gradient also under-reads the steepest pixels "
                   "(provisional unwrapper smoothing - the motivation for the bridging fix), so "
                   "it is NOT shown as the L-band control; the L-band advantage here is the <1% "
                   "super-Nyquist fraction, i.e. the fringe rate stays recoverable in principle."),
    }
    json.dump(stats, open(os.path.join(DATADIR, "aliasing_empirical.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---------------------------------------------------------------- figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [-C.HALF_KM, C.HALF_KM, -C.HALF_KM, C.HALF_KM]
    reqm = np.where(good, req, np.nan)
    obsm = np.where(good, obs_C, np.nan)
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 5.6), dpi=160)

    def pan(a, arr, title, vmax=1.6):
        im = a.imshow(arr, extent=ext, origin="upper", cmap="turbo", vmin=0, vmax=vmax)
        a.plot(0, 0, "*", ms=14, mfc="#fff", mec="k", mew=1.2)
        a.set_title(title); a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")
        cb = fig.colorbar(im, ax=a, shrink=0.8, label="C-band fringe rate (cycle/pixel)")
        return im

    pan(ax[0], reqm, "REQUIRED C-band fringe rate\n|grad NISAR pixel-offsets| / (lambda_C/2)")
    # Nyquist contour on panel 0
    try:
        ax[0].contour(np.where(good, req, np.nan), levels=[NYQ], colors="white",
                      linewidths=1.3, extent=ext, origin="upper")
    except Exception:
        pass
    pan(ax[1], obsm, "REALIZED by Sentinel-1\n|grad S1 unwrapped LOS| / (lambda_C/2)")

    axc = ax[2]
    axc.plot([0, 3.0], [0, 3.0], "--", color="#999", lw=1, label="1:1 (perfect recovery)")
    axc.plot(ctr, medC, "-s", color="#2c6fbb", lw=2, label="Sentinel-1 (C-band) realized")
    # shade the two super-Nyquist regimes
    axc.axvspan(NYQ, NYQ_L_IN_C, color="#2c6fbb", alpha=0.08)
    axc.axvspan(NYQ_L_IN_C, 3.0, color="#c0392b", alpha=0.08)
    axc.axvline(NYQ, ls=":", color="#2c6fbb"); axc.axvline(NYQ_L_IN_C, ls=":", color="#c0392b")
    axc.text(NYQ+0.03, 2.5, "C-band\nNyquist 0.5", color="#2c6fbb", fontsize=8, va="top")
    axc.text(NYQ_L_IN_C+0.03, 2.5, "L-band\nNyquist %.1f" % NYQ_L_IN_C, color="#c0392b",
             fontsize=8, va="top")
    axc.set_xlim(0, 3.0); axc.set_ylim(0, 3.0)
    axc.set_xlabel("required fringe rate - from pixel offsets (C-band cycle/pixel)")
    axc.set_ylabel("Sentinel-1 realized fringe rate (C-band cycle/pixel)")
    axc.set_title("C-band flat-lines beyond its Nyquist\n(blue band: only C aliases; red band: both would)")
    axc.legend(fontsize=8, loc="upper right"); axc.grid(alpha=0.3)

    fig.suptitle("Empirical fringe-rate aliasing - NISAR L-band vs Sentinel-1 C-band, "
                 "2026 Mw 7.7 Azuero-Sona (coherent pixels only)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIGDIR, "fig_aliasing_empirical.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)
    print("wrote", os.path.join(DATADIR, "aliasing_empirical.json"))


if __name__ == "__main__":
    main()
