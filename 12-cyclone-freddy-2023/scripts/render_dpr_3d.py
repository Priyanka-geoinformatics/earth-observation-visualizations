"""Render the GPM-DPR 3D precipitation volume for Freddy (NASA-SVS-style, like the
0.12-0.18 segment of the Irma video): green->red liquid rain near the surface,
cyan->blue->purple frozen hydrometeors aloft, strong vertical exaggeration, low
oblique camera. Reads data/dpr/freddy_dpr_volume.npz.

  python -I scripts/render_dpr_3d.py            # still -> output/freddy_dpr_3d.png
  python -I scripts/render_dpr_3d.py --spin      # 120-frame orbit -> output/freddy_dpr_3d.mp4
"""
import os, sys
os.environ["PYVISTA_OFF_SCREEN"] = "true"
import numpy as np
import pyvista as pv
from matplotlib.colors import LinearSegmentedColormap, Normalize
pv.OFF_SCREEN = True

NPZ = "data/dpr/freddy_dpr_volume.npz"
OUT_PNG = "output/freddy_dpr_3d.png"
OUT_MP4 = "output/freddy_dpr_3d.mp4"
THRESH_LIQ = 0.5      # mm/hr, flat base-swath threshold
LIQ3D_MIN = 7.0       # mm/hr, only intense cores rise as 3D liquid (eyewall)
THRESH_ICE = 1.5      # mm/hr, ice draw threshold (sparser -> spires not canopy)
VEXAG = 7.0           # vertical exaggeration (km plotted per km real)
MELT_KM = 5.2         # liquid below, frozen above
BIN_STRIDE = 1
WIN_KM = 200          # half-size of the horizontal crop around eye

LIQUID = LinearSegmentedColormap.from_list("liq", [
    "#1a9c54", "#4fb848", "#8fd14a", "#c6e24a", "#f2e23a",
    "#f7b32e", "#f2821f", "#e8511c", "#d62f2f", "#9e1a2f"])
FROZEN = LinearSegmentedColormap.from_list("frz", [
    "#49c6ef", "#2aa8e6", "#2f7fd6", "#3a4fd0", "#5a3ac8", "#7a2fb8"])
NL = Normalize(0.3, 40); NF = Normalize(0.5, 12)


def main():
    spin = "--spin" in sys.argv
    z = np.load(NPZ)
    lon, lat, precip, alt = z["lon"], z["lat"], z["precip"], z["alt"]
    psurf, eye = z["psurf"], z["eye"]
    clat, clon = float(eye[0]), float(eye[1])
    kx = 111.0 * np.cos(np.radians(clat)); ky = 111.0
    X2 = (lon - clon) * kx; Y2 = (lat - clat) * ky     # (ns,49) km

    ns, nray, nbin = precip.shape
    inwin = (np.abs(X2) < WIN_KM) & (np.abs(Y2) < WIN_KM)

    def build(mask_fn, cmap, norm):
        xs, ys, zs, rgb = [], [], [], []
        for k in range(0, nbin, BIN_STRIDE):
            pr = precip[:, :, k]; a = alt[:, :, k]
            m = mask_fn(pr, a) & (a >= 0) & inwin
            if not m.any():
                continue
            xs.append(X2[m]); ys.append(Y2[m]); zs.append(a[m] * VEXAG)
            rgb.append(cmap(norm(pr[m]))[:, :3])
        if not xs:
            return None
        pts = np.column_stack([np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)])
        pd = pv.PolyData(pts)
        pd["rgb"] = (np.concatenate(rgb) * 255).astype(np.uint8)
        return pd

    liquid = build(lambda pr, a: (pr > LIQ3D_MIN) & (a < MELT_KM), LIQUID, NL)
    ice = build(lambda pr, a: (pr > THRESH_ICE) & (a >= MELT_KM), FROZEN, NF)
    print(f"liquid voxels: {liquid.n_points:,}  ice voxels: {ice.n_points:,}")

    cube = pv.Cube(x_length=5, y_length=5, z_length=0.125 * VEXAG)
    gliquid = liquid.glyph(geom=cube, scale=False, orient=False)
    gice = ice.glyph(geom=cube, scale=False, orient=False)

    # flat near-surface rain swath, as a solid colored floor (same voxel approach)
    ms = (psurf > THRESH_LIQ) & inwin
    spts = np.column_stack([X2[ms], Y2[ms], np.zeros(ms.sum())])
    surf = pv.PolyData(spts)
    surf["rgb"] = (LIQUID(NL(psurf[ms]))[:, :3] * 255).astype(np.uint8)
    gsurf = surf.glyph(geom=pv.Cube(x_length=5.2, y_length=5.2, z_length=1.2),
                       scale=False, orient=False)

    def make_plotter():
        pl = pv.Plotter(off_screen=True, window_size=(1920, 1080))
        pl.set_background("black")
        pl.add_mesh(gsurf, scalars="rgb", rgb=True, show_scalar_bar=False)
        pl.add_mesh(gliquid, scalars="rgb", rgb=True, show_scalar_bar=False)
        pl.add_mesh(gice, scalars="rgb", rgb=True, opacity=0.9, show_scalar_bar=False)
        return pl

    os.makedirs("output", exist_ok=True)
    pl = make_plotter()
    pl.camera.focal_point = (0, 0, 42)
    pl.camera.position = (170, -460, 95)
    pl.camera.up = (0, 0, 1)
    if not spin:
        pl.screenshot(OUT_PNG)
        print("wrote", OUT_PNG)
        pl.close(); return

    os.makedirs("frames_dpr", exist_ok=True)
    import math
    N = 120
    for n in range(N):
        ang = math.radians(360 * n / N)
        r = 440
        pl.camera.position = (r * math.sin(ang), -r * math.cos(ang), 150)
        pl.camera.focal_point = (0, 0, 35)
        pl.screenshot(f"frames_dpr/f{n:03d}.png")
        if n % 20 == 0:
            print("spin frame", n)
    pl.close()
    print("wrote frames_dpr/; encode with ffmpeg")


if __name__ == "__main__":
    main()
