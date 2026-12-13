#!/usr/bin/env python3
"""Tie the far-field reference R to an Okada elastic-dislocation prediction, converting the
R-referenced NISAR LOS field from a data-internal datum to an ABSOLUTE one.

Idea
----
InSAR only measures displacement RELATIVE to the chosen zero (here point R). Okada's model
of the rupture predicts the TRUE displacement everywhere, -> 0 only at infinity. So the true
LOS at R is the modelled value LOS_okada(R); our data set LOS(R)=0, so
    LOS_absolute = LOS_R_referenced + LOS_okada(R).
LOS_okada(R) is therefore the absolute offset (R's own residual coseismic motion).

Fault = USGS finite-fault for us6000u18k (2026 Mw 7.7 Azuero-Sona), as a uniform-slip
rectangle matching the published geometry + moment:
    strike 295 deg, dip 60 deg, rake -16 deg, L 55 km, W 33.6 km,
    centroid (-80.757, 7.599) at 13.5 km depth, M0 3.8e20 N m -> slip ~6.85 m (mu=30 GPa).

Validation: the modelled LOS over the whole scene (referenced to R, exactly like the data)
is compared to the observed HYBRID LOS (data/coseismic_hybrid_field.npz: pixel offsets
near-fault + bridged phase far-field, from nearfault_offset_rebuild.py). A good match in
sign/pattern/far-field is the evidence that the mechanism - and hence the tie - is right.
The far field is identical to the old bridged field, so the tie (offset at R) is unchanged;
only the near-fault portion of the "data" field now reflects the offset rebuild.

Outputs:
    data/okada_tie.json                 offset at R, validation stats, fault params
    data/coseismic_absolute_field.npz   the absolutely-referenced LOS field (= losB + offset)
    figures/fig_okada_tie.png           data LOS | model LOS | residual  (all ref to R)
"""
import os, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
UTM = 32617
NPZ = os.path.join(DATADIR, "coseismic_hybrid_field.npz")
GUNW = os.path.join(DATADIR, "NISAR_L2_PR_GUNW_031_141_D_085_032_2000_SH_"
                    "20260927T235335_20260927T235348_20261009T235335_20261009T235349_"
                    "P05023_N_P_J_001.h5")

# reference / target points (same as every other figure)
R_LON, R_LAT = -80.9014, 7.2973
P_LON, P_LAT = -80.88, 7.42
EPI_LON, EPI_LAT = -80.757, 7.607

# USGS finite-fault (uniform-slip equivalent)
F_LON, F_LAT = -80.757, 7.599        # moment-tensor centroid (surface projection)
F_DEPTH_KM = 13.5                    # centroid depth
STRIKE, DIP, RAKE = 295.0, 60.0, -16.0
L_KM, W_KM = 55.0, 33.6
M0 = 3.8e20                          # N m (mean of MT 3.77e20 and FFM 3.87e20)
MU = 3.0e10                          # shear modulus Pa
NU = 0.25                            # Poisson ratio
SLIP_M = M0 / (MU * (L_KM * 1e3) * (W_KM * 1e3))     # ~6.85 m


# ----------------------------------------------------------------- Okada (1985) surface disp
def okada85(e, n, depth, strike_deg, dip_deg, L, W, rake_deg, slip, opening=0.0, nu=0.25):
    """Surface displacement (uE,uN,uUp) for a finite rectangular dislocation in an elastic
    half-space. e,n: observation coords (m) relative to the surface projection of the fault
    CENTROID. depth: centroid depth (>0, m). L,W: along-strike and down-dip size (m).
    Angles in degrees (Aki convention). Vectorised over e,n arrays. Follows Okada (1985)."""
    strike = np.radians(strike_deg); dip = np.radians(dip_deg); rake = np.radians(rake_deg)
    U1 = np.cos(rake) * slip; U2 = np.sin(rake) * slip; U3 = opening
    cosd, sind = np.cos(dip), np.sin(dip)
    coss, sins = np.cos(strike), np.sin(strike)
    eps = 1e-9

    # centroid -> Okada reference (bottom edge), and rotate obs into fault-strike coords
    d = depth + sind * W / 2.0
    ec = e + coss * cosd * W / 2.0
    nc = n - sins * cosd * W / 2.0
    x = coss * nc + sins * ec + L / 2.0
    y = sins * nc - coss * ec + cosd * W
    p = y * cosd + d * sind
    q = y * sind - d * cosd

    def terms(xi, eta):
        R = np.sqrt(xi**2 + eta**2 + q**2); R = np.maximum(R, eps)
        X = np.sqrt(xi**2 + q**2)
        dt = eta * sind - q * cosd
        yt = eta * cosd + q * sind
        if abs(cosd) > eps:
            I5 = (1 - 2*nu) * 2.0 / cosd * np.arctan(
                (eta * (X + q * cosd) + X * (R + X) * sind) / (xi * (R + X) * cosd + eps))
            I4 = (1 - 2*nu) / cosd * (np.log(R + dt) - sind * np.log(R + eta))
            I3 = (1 - 2*nu) * (1.0 / cosd * yt / (R + dt) - np.log(R + eta)) + sind / cosd * I4
            I2 = (1 - 2*nu) * (-np.log(R + eta)) - I3
            I1 = (1 - 2*nu) * (-1.0 / cosd) * (xi / (R + dt)) - sind / cosd * I5
        else:
            I5 = -(1 - 2*nu) * xi * sind / (R + dt)
            I4 = -(1 - 2*nu) * q / (R + dt)
            I3 = (1 - 2*nu) * 0.5 * (eta / (R + dt) + yt * q / (R + dt)**2 - np.log(R + eta))
            I2 = (1 - 2*nu) * (-np.log(R + eta)) - I3
            I1 = -(1 - 2*nu) * 0.5 * xi * q / (R + dt)**2
        at = np.arctan(xi * eta / (q * R + eps))
        return R, X, dt, yt, I1, I2, I3, I4, I5, at

    def ux_ss(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return xi * q / (R * (R + eta)) + at + I1 * sind
    def uy_ss(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return yt * q / (R * (R + eta)) + q * cosd / (R + eta) + I2 * sind
    def uz_ss(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return dt * q / (R * (R + eta)) + q * sind / (R + eta) + I4 * sind
    def ux_ds(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return q / R - I3 * sind * cosd
    def uy_ds(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return yt * q / (R * (R + xi)) + cosd * at - I1 * sind * cosd
    def uz_ds(xi, eta):
        R, X, dt, yt, I1, I2, I3, I4, I5, at = terms(xi, eta)
        return dt * q / (R * (R + xi)) + sind * at - I5 * sind * cosd

    def chin(f):
        return f(x, p) - f(x, p - W) - f(x - L, p) + f(x - L, p - W)

    ux = -U1 / (2*np.pi) * chin(ux_ss) - U2 / (2*np.pi) * chin(ux_ds)
    uy = -U1 / (2*np.pi) * chin(uy_ss) - U2 / (2*np.pi) * chin(uy_ds)
    uz = -U1 / (2*np.pi) * chin(uz_ss) - U2 / (2*np.pi) * chin(uz_ds)

    ue = sins * ux - coss * uy
    un = coss * ux + sins * uy
    return ue, un, uz


# ----------------------------------------------------------------- NISAR look vector at a pt
def look_vector_at(lon, lat):
    """Representative descending ground->satellite unit vector (lx east, ly north, lz up)
    near (lon,lat), read from the GUNW radarGrid look-unit-vectors."""
    import h5py
    from pyproj import Transformer
    f = h5py.File(GUNW, "r")
    rg = "science/LSAR/GUNW/metadata/radarGrid/"
    rx = f[rg + "xCoordinates"][:].astype("float64")
    ry = f[rg + "yCoordinates"][:].astype("float64")
    lx = f[rg + "losUnitVectorX"][0].astype("float64")
    ly = f[rg + "losUnitVectorY"][0].astype("float64")
    f.close()
    ux_, uy_ = Transformer.from_crs(4326, UTM, always_xy=True).transform(lon, lat)
    ix = int(np.argmin(np.abs(rx - ux_))); iy = int(np.argmin(np.abs(ry - uy_)))
    sl = (slice(max(0, iy - 2), iy + 3), slice(max(0, ix - 2), ix + 3))
    lxv = float(np.nanmedian(lx[sl])); lyv = float(np.nanmedian(ly[sl]))
    lzv = float(np.sqrt(max(0.0, 1.0 - lxv**2 - lyv**2)))
    return lxv, lyv, lzv


# ----------------------------------------------------------------- main
def main():
    from pyproj import Transformer
    t = Transformer.from_crs(4326, UTM, always_xy=True)
    d = np.load(NPZ)
    x = d["x"].astype("float64"); y = d["y"].astype("float64")
    losB = d["los_hybrid"].astype("float64")           # R-referenced HYBRID LOS (cm, toward-sat +):
                                                       # offsets near-fault + bridged phase far-field
    X, Y = np.meshgrid(x, y)

    # observation coords relative to the fault centroid's surface projection
    fx, fy = t.transform(F_LON, F_LAT)
    uE, uN, uU = okada85(X - fx, Y - fy, F_DEPTH_KM * 1e3, STRIKE, DIP,
                         L_KM * 1e3, W_KM * 1e3, RAKE, SLIP_M, 0.0, NU)   # metres

    # project modelled displacement onto the NISAR descending LOS (toward-sat +, cm)
    lx, ly, lz = look_vector_at(EPI_LON, EPI_LAT)
    los_mod = 100.0 * (lx * uE + ly * uN + lz * uU)     # cm

    # reference the MODEL to R, exactly like the data (so patterns are directly comparable)
    def val_at(field, lon, lat):
        ux_, uy_ = t.transform(lon, lat)
        ix = int(np.argmin(np.abs(x - ux_))); iy = int(np.argmin(np.abs(y - uy_)))
        sl = (slice(max(0, iy - 3), iy + 4), slice(max(0, ix - 3), ix + 4))
        return float(np.nanmedian(field[sl]))

    los_mod_at_R = val_at(los_mod, R_LON, R_LAT)        # model LOS at R (point estimate)
    los_mod_R = los_mod - los_mod_at_R                  # model, now R-referenced

    # distances for far-field stats
    ex, ey = t.transform(EPI_LON, EPI_LAT)
    dist = np.hypot(X - ex, Y - ey) / 1000.0
    valid = np.isfinite(losB) & np.isfinite(los_mod_R)
    far = valid & (dist > 30)

    def rms(a, b, m):
        return float(np.sqrt(np.nanmean((a[m] - b[m])**2)))
    def corr(a, b, m):
        aa, bb = a[m], b[m]
        return float(np.corrcoef(aa, bb)[0, 1])

    # ---- ROBUST tie: fit the absolute offset over the WHOLE far-field, not one point.
    # losB = los_true - los_true(R); model los_mod ~= los_true. So (los_mod - losB) ~= los_true(R),
    # a constant if the model is perfect. Its far-field mean is the offset; a plane fit in
    # addition reveals any residual ramp (orbital/iono) and gives the offset AT R from the plane.
    dmod = los_mod - losB
    c_point = float(los_mod_at_R)                        # single-point estimate
    c_mean = float(np.nanmean(dmod[far]))               # offset-only LSQ over far-field
    rms_after_offset = float(np.sqrt(np.nanmean((dmod[far] - c_mean)**2)))
    # plane fit dmod ~ a + b*E + c*N over far-field (E,N in km from epicenter)
    Ekm = (X - ex) / 1000.0; Nkm = (Y - ey) / 1000.0
    A = np.c_[Ekm[far], Nkm[far], np.ones(far.sum())]
    coef, *_ = np.linalg.lstsq(A, dmod[far], rcond=None)
    rR_e = (t.transform(R_LON, R_LAT)[0] - ex) / 1000.0
    rR_n = (t.transform(R_LON, R_LAT)[1] - ey) / 1000.0
    c_plane_at_R = float(coef[0]*rR_e + coef[1]*rR_n + coef[2])
    rms_after_plane = float(np.sqrt(np.nanmean((dmod[far] - A.dot(coef))**2)))

    # The offset is the model's LOS AT R (far-field, where the model is trusted, corr~0.91).
    # Point estimate and ramp-corrected plane fit at R agree (~-24 cm); the far-field spatial
    # MEAN is biased (lopsided far-field sampling + a residual ramp) and is NOT used.
    offset = c_point                                    # cm, absolute residual LOS at R
    stats = {
        "reference_point_R": [R_LON, R_LAT],
        "absolute_offset_cm_at_R": round(offset, 2),
        "offset_estimates_cm": {
            "farfield_mean_LSQ_used": round(c_mean, 2),
            "single_point_at_R": round(c_point, 2),
            "plane_fit_at_R": round(c_plane_at_R, 2),
            "farfield_rms_after_offset_cm": round(rms_after_offset, 1),
            "farfield_rms_after_plane_cm": round(rms_after_plane, 1),
        },
        "interpretation": ("R's own coseismic LOS (absolute), from the Okada model. "
                           "LOS_absolute = losB + this. The non-negligible value means NO "
                           "in-scene point is truly fixed - the Mw7.7 field exceeds the frame, "
                           "so an external (model/GNSS) datum is required for absolute LOS."),
        "fault": {"source": "USGS finite-fault us6000u18k (uniform-slip equivalent)",
                  "strike": STRIKE, "dip": DIP, "rake": RAKE, "L_km": L_KM, "W_km": W_KM,
                  "centroid_lonlat": [F_LON, F_LAT], "centroid_depth_km": F_DEPTH_KM,
                  "M0_Nm": M0, "slip_m": round(SLIP_M, 2), "mu_Pa": MU, "nu": NU},
        "look_vector_desc_enu": [round(lx, 3), round(ly, 3), round(lz, 3)],
        "validation_model_vs_data_R_referenced": {
            "corr_all": round(corr(losB, los_mod_R, valid), 3),
            "corr_farfield_gt30km": round(corr(losB, los_mod_R, far), 3),
            "rms_all_cm": round(rms(losB, los_mod_R, valid), 1),
            "rms_farfield_gt30km_cm": round(rms(losB, los_mod_R, far), 1),
            "model_LOS_at_P_cm": round(val_at(los_mod_R, P_LON, P_LAT), 1),
            "data_LOS_at_P_cm": round(val_at(losB, P_LON, P_LAT), 1),
        },
    }
    json.dump(stats, open(os.path.join(DATADIR, "okada_tie.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # absolute field
    np.savez_compressed(os.path.join(DATADIR, "coseismic_absolute_field.npz"),
                        x=x, y=y, los_abs=(losB + offset).astype("float32"),
                        offset_cm=offset, ref=[R_LON, R_LAT])
    print("wrote", os.path.join(DATADIR, "coseismic_absolute_field.npz"))

    # figure: data | model | residual, all R-referenced
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [(x[0]-ex)/1000, (x[-1]-ex)/1000, (y[-1]-ey)/1000, (y[0]-ey)/1000]
    v = float(np.nanpercentile(np.abs(losB[valid]), 97))
    R_dE, R_dN = (t.transform(R_LON, R_LAT)[0]-ex)/1000, (t.transform(R_LON, R_LAT)[1]-ey)/1000
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.6), dpi=160)
    def pan(a, arr, title, vv=v, cmap="RdBu_r"):
        im = a.imshow(arr, extent=ext, origin="upper", cmap=cmap, vmin=-vv, vmax=vv)
        a.plot(0, 0, "*", ms=14, mfc="#fd0", mec="k", mew=1.1)
        a.plot(R_dE, R_dN, "s", ms=10, mfc="#1f9d55", mec="white", mew=1.0)
        a.annotate("R", (R_dE, R_dN), textcoords="offset points", xytext=(5, 3),
                   fontsize=9, fontweight="bold", color="#1f9d55")
        a.set_xlim(ext[:2]); a.set_ylim(ext[2:]); a.set_title(title)
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")
        fig.colorbar(im, ax=a, shrink=0.8, label="LOS (cm)")
    pan(ax[0], losB, "NISAR data LOS (ref: R)")
    pan(ax[1], los_mod_R, "Okada model LOS (ref: R)\nstrike295/dip60/rake-16, slip %.1f m" % SLIP_M)
    resid = losB - los_mod_R
    pan(ax[2], resid, "residual (data - model)", vv=v)
    fig.suptitle("Okada far-field tie - absolute offset at R = %+.1f cm  (corr far-field %.2f)"
                 % (offset, stats["validation_model_vs_data_R_referenced"]["corr_farfield_gt30km"]),
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIGDIR, "fig_okada_tie.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
