"""Volume-render MERRA-2 cloud liquid water + ice (QL+QI) over the Valencia DANA,
NASA-SVS style: height-exaggerated 3-D cloud volume, opacity + color driven by
value, draped on a geographic floor, with an orbiting camera.

  conda run -n melissa_viz python -I scripts/render_frames.py --preview
  conda run -n melissa_viz python -I scripts/render_frames.py --frames 600
"""
import os, sys, argparse, datetime as dt
import numpy as np
import pyvista as pv
pv.OFF_SCREEN = True
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
FRAMES = os.path.join(HERE, "frames")
os.makedirs(FRAMES, exist_ok=True)

# ---- domain (must match make_basemap.py) ----
LON0, LON1 = -10.0, 8.0
LAT0, LAT1 = 32.0, 47.0
NZ = 64                      # uniform height samples
ZTOP = 16.0                 # km
EXAG = 45.0                 # vertical exaggeration
WIN = (1600, 900)

# cloud colormap: translucent deep blue -> cyan -> white -> warm highlight
CLOUD_CMAP = LinearSegmentedColormap.from_list("clouds", [
    (0.00, "#15325c"), (0.25, "#2f7fb5"), (0.5, "#7fd4e8"),
    (0.78, "#f2fbff"), (1.0, "#fff4d6")])


def load():
    z = np.load(os.path.join(DATA, "dana_qlqi.npz"))
    QC = (z["QL"] + z["QI"]).astype("float32") * 1000.0   # g/kg  (T,Z,Y,X)
    Hk = z["H"].astype("float32") / 1000.0                # km
    t = z["time"].astype("datetime64[s]")
    return QC, Hk, z["lat"], z["lon"], t


def regrid(QC, Hk, ztar):
    """Interp each column from model levels onto uniform heights ztar (km)."""
    T, Z, Y, X = QC.shape
    out = np.zeros((T, len(ztar), Y, X), "float32")
    for ti in range(T):
        Hr = Hk[ti, ::-1]; Qr = QC[ti, ::-1]            # ascending height
        for j in range(Y):
            for i in range(X):
                out[ti, :, j, i] = np.interp(ztar, Hr[:, j, i], Qr[:, j, i],
                                             left=0.0, right=0.0)
    return out


def volume(vol, spacing):
    g = pv.ImageData(dimensions=vol.shape, spacing=spacing)
    g["qc"] = vol.flatten(order="F")
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--frames", type=int, default=600)
    args = ap.parse_args()

    QC, Hk, lat, lon, times = load()
    T, Z, Y, X = QC.shape
    ztar = np.linspace(0.3, ZTOP, NZ)
    print("regridding...", flush=True)
    V = regrid(QC, Hk, ztar)                              # (T,NZ,Y,X)
    # orient so array is (X,Y,Z) for ImageData(dimensions=(X,Y,NZ))
    V = np.transpose(V, (0, 3, 2, 1))                     # (T,X,Y,NZ)
    vmax = float(np.percentile(V[V > 0], 99.5)) if (V > 0).any() else 1.0
    print("vmax g/kg", round(vmax, 4), flush=True)

    # geographic spacing (km per grid cell)
    latm = 0.5 * (LAT0 + LAT1)
    sx = (lon[1] - lon[0]) * 111.0 * np.cos(np.radians(latm))
    sy = (lat[1] - lat[0]) * 111.0
    sz = (ztar[1] - ztar[0]) * EXAG
    spacing = (abs(sx), abs(sy), abs(sz))
    Lx, Ly = abs(sx) * X, abs(sy) * Y

    # opacity transfer: transparent at 0, ramp (sqrt) to opaque
    opac = np.clip(np.sqrt(np.linspace(0, 1, 256)) * 1.15, 0, 1)
    opac[0] = 0.0

    # floor with basemap texture
    tex = pv.read_texture(os.path.join(DATA, "basemap.png"))
    floor = pv.Plane(center=(Lx / 2, Ly / 2, 0), direction=(0, 0, 1),
                     i_size=Lx, j_size=Ly)
    floor.active_texture_coordinates = np.c_[
        (floor.points[:, 0] / Lx), (floor.points[:, 1] / Ly)].astype("float32")

    def frame_times(nf):
        return np.linspace(0, T - 1, nf)

    nf = 3 if args.preview else args.frames
    fts = frame_times(nf)

    for k, ft in enumerate(fts):
        i0 = int(np.floor(ft)); i1 = min(i0 + 1, T - 1); f = ft - i0
        vol = (1 - f) * V[i0] + f * V[i1]
        tnow = times[i0]

        p = pv.Plotter(off_screen=True, window_size=WIN)
        p.set_background("#05070d")
        p.add_mesh(floor, texture=tex, ambient=0.5, diffuse=0.6)
        p.add_volume(volume(vol, spacing), scalars="qc", cmap=CLOUD_CMAP,
                     opacity=opac, clim=[0, vmax], shade=True,
                     ambient=0.35, diffuse=0.9, specular=0.3,
                     show_scalar_bar=False)

        # orbiting camera
        ang = np.radians(-60 + 300 * (k / max(nf - 1, 1)))
        cx, cy = Lx / 2, Ly / 2
        R = max(Lx, Ly) * 1.15
        zc = sz * NZ
        p.camera.focal_point = (cx, cy, zc * 0.35)
        p.camera.position = (cx + R * np.cos(ang), cy + R * np.sin(ang), zc * 1.5)
        p.camera.up = (0, 0, 1)

        ts = str(tnow)[:13].replace("T", "  ") + ":00 UTC"
        p.add_text("Cloud Liquid Water and Ice Mixing Ratio",
                   position="upper_left", font_size=15, color="white")
        p.add_text("Valencia Flood  -  Cut-off Low (DANA)  -  October 2024",
                   position=(18, WIN[1] - 62), font_size=10, color="#9fc6e0")
        p.add_text(ts, position="lower_right", font_size=12, color="white")

        out = os.path.join(FRAMES, (f"preview_{k}.png" if args.preview else f"f{k:04d}.png"))
        p.screenshot(out)
        p.close()
        if k % 20 == 0 or args.preview:
            print(f"frame {k+1}/{nf} {ts}", flush=True)
    print("DONE", nf, "frames ->", FRAMES)


if __name__ == "__main__":
    main()
