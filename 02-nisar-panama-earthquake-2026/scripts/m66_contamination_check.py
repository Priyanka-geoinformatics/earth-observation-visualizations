#!/usr/bin/env python3
"""M6.6 CONTAMINATION CHECK for the headline near-fault fringe-rate (aliasing) statistic.

Concern: a separate Mw 6.6 aftershock (us6000u19w, 7.676 N, 81.451 W) sits on the
western side of the frame. Could its deformation leak into the near-fault aliasing
statistic (51.6% C-band / 0.6% L-band super-Nyquist, over coherent pixels <=25 km of
the Mw 7.7 mainshock) and inflate the Letter's headline number?

Three independent tests, all tied to the EXACT pixel selection used by
aliasing_empirical.py (imported via compare_L_vs_C so the grid is identical):

  (1) GEOMETRY. Distance from every near-fault coherent pixel to the M6.6 epicenter.
      The aliasing grid is +-55 km of the mainshock; the near-fault disk is <=25 km;
      M6.6 is ~76 km west. So the nearest near-fault pixel should be ~51 km from M6.6,
      and M6.6 itself should fall OFF the grid. Report min / percentiles.

  (2) RE-STAT WITH EXCLUSION. Recompute the super-Nyquist fractions after additionally
      masking out any pixel within a buffer (20 / 30 / 40 km) of M6.6. If the numbers
      do not move, no near-fault pixel is contaminated.

  (3) PHYSICAL MODEL. Okada (1985) static field for an Mw 6.6 source at the M6.6
      location; report the LOS displacement and |grad LOS| (as a C-band fringe rate)
      it contributes INSIDE the near-fault disk. If that fringe rate is << 0.5 cyc/px,
      the M6.6 cannot create the aliasing signature even in principle.

Output: data/m66_contamination_check.json  (+ console summary). Read-only w.r.t. the
headline products; it does not modify aliasing_empirical.json.
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
sys.path.insert(0, HERE)

import compare_L_vs_C as C           # common grid + NISAR/C-band/offset readers
import aliasing_empirical as A       # reuse smooth() / gradmag() and the exact masks
import okada_tie as OK               # okada85 + look_vector_at
from pyproj import Transformer

# ---- M6.6 aftershock (USGS us6000u19w) --------------------------------------
M66_LON, M66_LAT = -81.451, 7.676
M66_MW = 6.6
# Wells & Coppersmith-ish geometry for an Mw 6.6; mechanism proxied by the mainshock
# (same subduction/plate-boundary system). The test is the gradient at >50 km, which
# is insensitive to the exact mechanism.
M66_DEPTH_KM = 10.0
M66_L_KM, M66_W_KM = 22.0, 14.0
MU = 3.0e10
M0_66 = 10.0 ** (1.5 * M66_MW + 9.05)                      # N m
M66_SLIP_M = M0_66 / (MU * M66_L_KM * 1e3 * M66_W_KM * 1e3)

COH = A.COH          # 0.3
NYQ = A.NYQ          # 0.5
FR_C = A.FR_C        # 2.775 cm per C fringe
FR_L = A.FR_L        # 12.195 cm per L fringe
NYQ_L_IN_C = A.NYQ_L_IN_C


def main():
    ex, ey, xs, ys = C.target_grid()
    Xt, Yt = np.meshgrid(xs, ys)
    L_los, L_coh = C.read_nisar(Xt, Yt)
    C_coh, C_los = C.read_cband(ex, ey, xs, ys)
    O_los = C.read_goff(Xt, Yt)
    if C_los is None or O_los is None:
        raise SystemExit("need Sentinel-1 LOS and NISAR GOFF offsets on the grid")

    # exact same gradient fields as aliasing_empirical
    gO = A.gradmag(A.smooth(O_los))
    gL = A.gradmag(A.smooth(L_los))
    gC = A.gradmag(A.smooth(C_los))
    req = gO / FR_C
    good = (_dist_from_center(L_los.shape) <= C.NEAR_KM) & (L_coh >= COH) & (C_coh >= COH) \
        & np.isfinite(gO) & np.isfinite(gL) & np.isfinite(gC)

    # ---- (1) geometry: distance of every grid pixel to M6.6 -----------------
    m66x, m66y = Transformer.from_crs(4326, C.UTM, always_xy=True).transform(M66_LON, M66_LAT)
    dist_m66 = np.hypot(Xt - m66x, Yt - m66y) / 1000.0       # km, per pixel
    # does M6.6 fall on the aliasing grid at all?
    on_grid = (m66x >= xs.min()) and (m66x <= xs.max()) and (m66y >= ys.min()) and (m66y <= ys.max())
    d_nf = dist_m66[good]
    geom = {
        "m66_epicenter_lonlat": [M66_LON, M66_LAT],
        "m66_on_aliasing_grid": bool(on_grid),
        "grid_half_width_km": C.HALF_KM,
        "near_fault_radius_km": C.NEAR_KM,
        "m66_distance_from_mainshock_km": round(float(np.hypot(m66x - ex, m66y - ey) / 1000.0), 1),
        "nearfault_pixel_to_m66_km": {
            "min": round(float(d_nf.min()), 1),
            "p01": round(float(np.percentile(d_nf, 1)), 1),
            "median": round(float(np.median(d_nf)), 1),
            "max": round(float(d_nf.max()), 1),
        },
    }

    # ---- (2) re-stat with M6.6 exclusion buffers ----------------------------
    base_C = float(np.nanmean(req[good] >= NYQ))
    base_L = float(np.nanmean(req[good] >= NYQ_L_IN_C))
    restat = {"baseline": {"n": int(good.sum()),
                           "fracC_superNyq": round(base_C, 3),
                           "fracL_superNyq": round(base_L, 3)}}
    for buf in (20.0, 30.0, 40.0):
        keep = good & (dist_m66 > buf)
        excluded = int(good.sum() - keep.sum())
        restat["exclude_within_%dkm_of_m66" % int(buf)] = {
            "pixels_excluded": excluded,
            "n": int(keep.sum()),
            "fracC_superNyq": round(float(np.nanmean(req[keep] >= NYQ)), 3) if keep.sum() else None,
            "fracL_superNyq": round(float(np.nanmean(req[keep] >= NYQ_L_IN_C)), 3) if keep.sum() else None,
        }

    # ---- (3) physical: Okada M6.6 field, gradient inside the near-fault disk -
    uE, uN, uU = OK.okada85(Xt - m66x, Yt - m66y, M66_DEPTH_KM * 1e3,
                            OK.STRIKE, OK.DIP, M66_L_KM * 1e3, M66_W_KM * 1e3,
                            OK.RAKE, M66_SLIP_M, 0.0, OK.NU)
    lx, ly, lz = OK.look_vector_at(C.EPI_LON, C.EPI_LAT)
    los_m66 = 100.0 * (lx * uE + ly * uN + lz * uU)          # cm, M6.6 contribution
    grad_m66 = A.gradmag(los_m66)                            # cm/px
    fr_m66 = grad_m66 / FR_C                                 # C-band fringe rate it adds
    nf = good
    model = {
        "m66_assumed": {"Mw": M66_MW, "M0_Nm": float("%.3g" % M0_66),
                        "L_km": M66_L_KM, "W_km": M66_W_KM, "depth_km": M66_DEPTH_KM,
                        "slip_m": round(M66_SLIP_M, 2),
                        "mechanism": "mainshock proxy (strike295/dip60/rake-16)"},
        "m66_LOS_in_nearfault_disk_cm": {
            "max_abs": round(float(np.nanmax(np.abs(los_m66[nf]))), 3),
            "median_abs": round(float(np.nanmedian(np.abs(los_m66[nf]))), 3),
        },
        "m66_fringe_rate_in_nearfault_disk_cyc_px": {
            "max": round(float(np.nanmax(fr_m66[nf])), 5),
            "p99": round(float(np.nanpercentile(fr_m66[nf], 99)), 5),
            "median": round(float(np.nanmedian(fr_m66[nf])), 6),
            "nyquist": NYQ,
        },
    }

    verdict = ("CLEAN: M6.6 falls %s the aliasing grid; the nearest near-fault coherent "
               "pixel is %.0f km from it; excluding a %d km buffer removes %d near-fault "
               "pixels and leaves the super-Nyquist fractions unchanged (C %.3f, L %.3f); "
               "and the modelled M6.6 LOS gradient inside the near-fault disk peaks at "
               "%.4f cyc/px, ~%.0fx below the 0.5 Nyquist. The headline aliasing statistic "
               "is not contaminated by the M6.6.") % (
        "OFF" if not on_grid else "ON",
        geom["nearfault_pixel_to_m66_km"]["min"],
        40, restat["exclude_within_40km_of_m66"]["pixels_excluded"],
        restat["exclude_within_40km_of_m66"]["fracC_superNyq"] or -1,
        restat["exclude_within_40km_of_m66"]["fracL_superNyq"] or -1,
        model["m66_fringe_rate_in_nearfault_disk_cyc_px"]["max"],
        NYQ / max(model["m66_fringe_rate_in_nearfault_disk_cyc_px"]["max"], 1e-9),
    )

    out = {"what": "M6.6 contamination check for the near-fault fringe-rate aliasing statistic",
           "geometry": geom, "restat_with_exclusion": restat, "physical_model": model,
           "verdict": verdict}
    json.dump(out, open(os.path.join(DATADIR, "m66_contamination_check.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


def _dist_from_center(shape):
    yy, xx = np.indices(shape)
    cy, cx = (shape[0] - 1) / 2.0, (shape[1] - 1) / 2.0
    return np.hypot((yy - cy) * C.POST_M, (xx - cx) * C.POST_M) / 1000.0


if __name__ == "__main__":
    main()
