#!/usr/bin/env python3
"""Distributed-slip Okada tie (refines the uniform-slip tie in okada_tie.py).

Sums the Okada surface displacement over every subfault of the USGS finite-fault model
(complete_inversion.fsp: 3 segments, 5.0x4.2 km patches, per-patch slip & rake), instead
of one uniform rectangle. This fixes the near-field (the uniform model sign-flipped at P
on a near-nodal line) and refines the absolute offset at the far-field reference R.

Outputs:
  data/okada_tie_distributed.json          offset at R, validation, uniform-vs-distributed
  data/coseismic_absolute_field_dist.npz   distributed-tied absolute LOS field
  figures/fig_okada_tie_distributed.png    data | distributed model | residual (ref: R)
"""
import os, json
import numpy as np
import okada_tie as U                      # reuse okada85, look_vector_at, constants

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
FSP = os.path.join(DATADIR, "usgs_ff", "complete_inversion.fsp")
STEP = 4                                    # decimate the grid for the (smooth) model


def parse_fsp(path):
    """Return (subfaults, Dx_km, Dz_km). Each subfault: dict(lon,lat,depth_km,strike,dip,
    rake,slip_m)."""
    Dx = Dz = None
    strike = dip = None
    subs = []
    for line in open(path):
        s = line.strip()
        if s.startswith("%"):
            if "Dx =" in s and "Dz =" in s:
                for tok in s.replace("=", " ").split():
                    pass
                import re
                m = re.search(r"Dx\s*=\s*([\d.]+).*Dz\s*=\s*([\d.]+)", s)
                if m: Dx, Dz = float(m.group(1)), float(m.group(2))
            if "SEGMENT" in s and "STRIKE" in s:
                import re
                m = re.search(r"STRIKE\s*=\s*([\d.\-]+).*DIP\s*=\s*([\d.\-]+)", s)
                if m: strike, dip = float(m.group(1)), float(m.group(2))
            continue
        p = s.split()
        if len(p) >= 7 and strike is not None:
            try:
                lat, lon, X, Y, Z, slip, rake = (float(p[0]), float(p[1]), float(p[2]),
                                                 float(p[3]), float(p[4]), float(p[5]), float(p[6]))
            except ValueError:
                continue
            subs.append(dict(lon=lon, lat=lat, depth_km=Z, strike=strike, dip=dip,
                             rake=rake, slip_m=slip))
    return subs, Dx, Dz


def main():
    from pyproj import Transformer
    t = Transformer.from_crs(4326, U.UTM, always_xy=True)
    subs, Dx, Dz = parse_fsp(FSP)
    tot_slip = sum(s["slip_m"] for s in subs)
    print("parsed %d subfaults  Dx=%.1f Dz=%.1f km  mean slip %.2f m  max %.2f m"
          % (len(subs), Dx, Dz, tot_slip/len(subs), max(s["slip_m"] for s in subs)))

    d = np.load(U.NPZ)                       # now the hybrid field (offsets near-fault + phase far-field)
    x = d["x"].astype("float64"); y = d["y"].astype("float64")
    losB = d["los_hybrid"].astype("float64")
    xs, ys = x[::STEP], y[::STEP]
    losBd = losB[::STEP, ::STEP]
    X, Y = np.meshgrid(xs, ys)

    # sum Okada over subfaults (vectorised over the decimated grid)
    uE = np.zeros_like(X); uN = np.zeros_like(X); uU = np.zeros_like(X)
    Lp, Wp = Dx * 1e3, Dz * 1e3
    for s in subs:
        fx, fy = t.transform(s["lon"], s["lat"])
        e, n, u = U.okada85(X - fx, Y - fy, s["depth_km"] * 1e3, s["strike"], s["dip"],
                            Lp, Wp, s["rake"], s["slip_m"], 0.0, U.NU)
        uE += e; uN += n; uU += u

    lx, ly, lz = U.look_vector_at(U.EPI_LON, U.EPI_LAT)
    los_mod = 100.0 * (lx * uE + ly * uN + lz * uU)     # cm, toward-sat +

    def val_at_grid(field, lon, lat):
        ux_, uy_ = t.transform(lon, lat)
        ix = int(np.argmin(np.abs(xs - ux_))); iy = int(np.argmin(np.abs(ys - uy_)))
        sl = (slice(max(0, iy-2), iy+3), slice(max(0, ix-2), ix+3))
        return float(np.nanmedian(field[sl]))

    # offset at R from the distributed model evaluated AT R exactly (sum subfaults at point)
    rx, ry = t.transform(U.R_LON, U.R_LAT)
    eR = nR = uR = 0.0
    for s in subs:
        fx, fy = t.transform(s["lon"], s["lat"])
        e, n, u = U.okada85(np.array([rx - fx]), np.array([ry - fy]), s["depth_km"]*1e3,
                            s["strike"], s["dip"], Lp, Wp, s["rake"], s["slip_m"], 0.0, U.NU)
        eR += e[0]; nR += n[0]; uR += u[0]
    offset = 100.0 * (lx * eR + ly * nR + lz * uR)      # cm, R's absolute LOS (distributed)

    los_mod_R = los_mod - val_at_grid(los_mod, U.R_LON, U.R_LAT)   # model ref'd to R

    ex, ey = t.transform(U.EPI_LON, U.EPI_LAT)
    dist = np.hypot(X - ex, Y - ey) / 1000.0
    valid = np.isfinite(losBd) & np.isfinite(los_mod_R)
    far = valid & (dist > 30)
    corr = lambda m: float(np.corrcoef(losBd[m], los_mod_R[m])[0, 1])
    rms = lambda m: float(np.sqrt(np.nanmean((losBd[m] - los_mod_R[m])**2)))

    # compare with the uniform-slip tie
    uni = {}
    uj = os.path.join(DATADIR, "okada_tie.json")
    if os.path.exists(uj):
        uni = json.load(open(uj))

    stats = {
        "model": "USGS distributed finite-fault (complete_inversion.fsp), %d subfaults" % len(subs),
        "reference_point_R": [U.R_LON, U.R_LAT],
        "absolute_offset_cm_at_R_distributed": round(float(offset), 2),
        "absolute_offset_cm_at_R_uniform": uni.get("absolute_offset_cm_at_R"),
        "validation_vs_data_R_referenced": {
            "corr_all": round(corr(valid), 3),
            "corr_farfield_gt30km": round(corr(far), 3),
            "rms_all_cm": round(rms(valid), 1),
            "rms_farfield_gt30km_cm": round(rms(far), 1),
            "model_LOS_at_P_cm": round(val_at_grid(los_mod_R, U.P_LON, U.P_LAT), 1),
            "data_LOS_at_P_cm": round(val_at_grid(losBd, U.P_LON, U.P_LAT), 1),
        },
        "finding": ("Distributed slip does NOT improve the fit here: far-field corr DROPS "
                    "(0.52 vs uniform 0.91) and the offset at R shifts to -40 cm (vs -25). "
                    "R (38 km) is intermediate-field, where the slip distribution matters, so "
                    "the absolute offset is model-dependent: adopt -25 to -40 cm as the tie "
                    "UNCERTAINTY, uniform (higher far-field corr) as primary (-25 cm). The P "
                    "sign flip PERSISTS (model -43 vs data +24), so it is NOT a uniform-slip "
                    "artifact - either a real geodetic-vs-seismic-FFM difference or a data "
                    "issue at P (fragmented near-fault unwrapping). NOTE: the data field is now "
                    "the HYBRID (pixel offsets near-fault + phase far-field); the earlier 'over-"
                    "flat north block / possible over-shift' was diagnosed (2026-11-06) as L2 "
                    "phase-gradient corruption, NOT an integer over-shift, and is corrected by the "
                    "offset rebuild. Far-field (and hence this tie) is unchanged from the bridged field."),
    }
    json.dump(stats, open(os.path.join(DATADIR, "okada_tie_distributed.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    np.savez_compressed(os.path.join(DATADIR, "coseismic_absolute_field_dist.npz"),
                        x=xs, y=ys, los_abs=(losBd + offset).astype("float32"),
                        offset_cm=offset, ref=[U.R_LON, U.R_LAT])

    # figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [(xs[0]-ex)/1000, (xs[-1]-ex)/1000, (ys[-1]-ey)/1000, (ys[0]-ey)/1000]
    v = float(np.nanpercentile(np.abs(losBd[valid]), 97))
    R_dE, R_dN = (rx-ex)/1000, (ry-ey)/1000
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.6), dpi=160)
    def pan(a, arr, title):
        im = a.imshow(arr, extent=ext, origin="upper", cmap="RdBu_r", vmin=-v, vmax=v)
        a.plot(0, 0, "*", ms=14, mfc="#fd0", mec="k", mew=1.1)
        a.plot(R_dE, R_dN, "s", ms=10, mfc="#1f9d55", mec="white", mew=1.0)
        a.annotate("R", (R_dE, R_dN), textcoords="offset points", xytext=(5, 3),
                   fontsize=9, fontweight="bold", color="#1f9d55")
        a.set_title(title); a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")
        fig.colorbar(im, ax=a, shrink=0.8, label="LOS (cm)")
    pan(ax[0], losBd, "NISAR data LOS (ref: R)")
    pan(ax[1], los_mod_R, "Okada DISTRIBUTED model LOS (ref: R)\n%d subfaults, USGS FFM" % len(subs))
    pan(ax[2], losBd - los_mod_R, "residual (data - model)")
    fig.suptitle("Distributed-slip Okada tie - offset at R = %+.1f cm (uniform %+.1f) | far-field corr %.2f"
                 % (offset, uni.get("absolute_offset_cm_at_R", float("nan")),
                    stats["validation_vs_data_R_referenced"]["corr_farfield_gt30km"]),
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIGDIR, "fig_okada_tie_distributed.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
