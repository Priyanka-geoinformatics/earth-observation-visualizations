"""Globe volume render of MERRA-2 cloud liquid water + ice (QL+QI), NASA-SVS style:
a grey shaded-relief Earth with graticule, the cloud field as a height-exaggerated
radial shell (opacity + color driven by value, jet colormap) on a black background,
camera centred on Valencia for the DANA window.

  conda run -n melissa_viz python -I -u scripts/render_globe.py --preview
  conda run -n melissa_viz python -I -u scripts/render_globe.py --frames 600
"""
import os, argparse
import numpy as np
import pyvista as pv
pv.OFF_SCREEN = True
from scipy.ndimage import map_coordinates, gaussian_filter

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
FRAMES = os.path.join(HERE, "frames")
os.makedirs(FRAMES, exist_ok=True)

# ---- geometry / style ----
N = 300                 # volume box resolution per axis
SHELL = 0.34            # cloud-shell thickness as fraction of Earth radius (exaggeration)
HTOP = 18.0             # km mapped onto the shell
NH = 48                 # uniform height samples
BOX = 1.0 + SHELL + 0.02
WIN = (1600, 900)
VAL_LAT, VAL_LON = 39.47, -0.38   # Valencia


def load():
    z = np.load(os.path.join(DATA, "dana_qlqi_global.npz"))
    QC = (z["QL"] + z["QI"]).astype("float32") * 1000.0   # g/kg (T,Z,Y,X)
    Hk = z["H"].astype("float32") / 1000.0                # km
    t = z["time"].astype("datetime64[s]")
    return QC, Hk, z["lat"], z["lon"], t


def regrid_time(QC_t, Hk_t, hgrid):
    """One timestep -> QC on uniform heights (NH,Y,X)."""
    Z, Y, X = QC_t.shape
    out = np.zeros((len(hgrid), Y, X), "float32")
    Hr = Hk_t[::-1]; Qr = QC_t[::-1]
    for j in range(Y):
        for i in range(X):
            out[:, j, i] = np.interp(hgrid, Hr[:, j, i], Qr[:, j, i], left=0, right=0)
    return out


def build_geometry(lat, lon):
    """Precompute per-voxel sampling coords into a (NH,Y,X) height cube."""
    ax = np.linspace(-BOX, BOX, N).astype("float32")
    X3, Y3, Z3 = np.meshgrid(ax, ax, ax, indexing="ij")
    r = np.sqrt(X3**2 + Y3**2 + Z3**2)
    valid = (r >= 1.0) & (r <= 1.0 + SHELL)
    hkm = (r - 1.0) / SHELL * HTOP                       # 0..HTOP
    latd = np.degrees(np.arcsin(np.clip(Z3 / np.maximum(r, 1e-6), -1, 1)))
    lond = np.degrees(np.arctan2(Y3, X3))
    # fractional indices into (NH, lat, lon)
    h_idx = hkm / HTOP * (NH - 1)
    lat_idx = (latd - lat[0]) / (lat[1] - lat[0])
    lon_idx = (lond - lon[0]) / (lon[1] - lon[0])
    coords = np.vstack([h_idx[valid], lat_idx[valid], lon_idx[valid]])
    return valid, coords


def earth_sphere(flip_v=False):
    nlo, nla = 361, 181
    lon = np.linspace(-180, 180, nlo)
    lat = np.linspace(-90, 90, nla)
    LO, LA = np.meshgrid(np.radians(lon), np.radians(lat))
    x = np.cos(LA) * np.cos(LO); y = np.cos(LA) * np.sin(LO); z = np.sin(LA)
    grid = pv.StructuredGrid(x, y, z)
    # derive tcoords from the actual point ordering -> guaranteed consistent
    pts = grid.points
    plon = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    plat = np.degrees(np.arcsin(np.clip(pts[:, 2], -1, 1)))
    u = (plon + 180) / 360.0
    v = (plat + 90) / 180.0
    if flip_v:
        v = 1.0 - v
    grid.active_texture_coordinates = np.c_[u, v].astype("float32")
    tex = pv.read_texture(os.path.join(DATA, "earth_grey.png"))
    return grid, tex


def graticule(step=30, r=1.004):
    lines = []
    for lo in range(-180, 181, step):
        la = np.linspace(-90, 90, 90)
        lines.append(np.c_[np.cos(np.radians(la))*np.cos(np.radians(lo)),
                           np.cos(np.radians(la))*np.sin(np.radians(lo)),
                           np.sin(np.radians(la))] * r)
    for la in range(-60, 61, step):
        lo = np.linspace(-180, 180, 180)
        lines.append(np.c_[np.cos(np.radians(la))*np.cos(np.radians(lo)),
                           np.cos(np.radians(la))*np.sin(np.radians(lo)),
                           np.sin(np.radians(la))*np.ones_like(lo)] * r)
    out = pv.MultiBlock([pv.lines_from_points(l) for l in lines]).combine()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--frames", type=int, default=600)
    ap.add_argument("--start", type=int, default=0)     # first frame index (chunking)
    ap.add_argument("--count", type=int, default=0)     # frames to render (0 = all)
    ap.add_argument("--drift", type=float, default=28.0)  # total camera azimuth swing (deg)
    ap.add_argument("--framedir", default=FRAMES)       # where to write frames
    args = ap.parse_args()
    framedir = args.framedir
    os.makedirs(framedir, exist_ok=True)

    QC, Hk, lat, lon, times = load()
    T = QC.shape[0]
    hgrid = np.linspace(0.3, HTOP, NH)
    print("building geometry...", flush=True)
    valid, coords = build_geometry(lat, lon)

    print("regridding heights...", flush=True)
    cubes = [gaussian_filter(regrid_time(QC[ti], Hk[ti], hgrid), (0.7, 0.9, 0.9))
             for ti in range(T)]

    grid, tex = earth_sphere()
    grat = graticule()

    CLIM = 0.14                                   # g/kg colour-scale top (fixed)
    op = [0.0, 0.05, 0.18, 0.42, 0.70, 0.90]      # opacity transfer nodes

    def cube_to_vol(cube):
        flat = map_coordinates(cube, coords, order=1, mode="nearest").astype("float32")
        vol = np.zeros((N, N, N), "float32")
        vol[valid] = flat
        return vol.flatten(order="F")

    nf = 3 if args.preview else args.frames
    fts = np.linspace(0, T - 1, nf)
    vlat, vlon = np.radians(VAL_LAT), np.radians(VAL_LON)

    k0 = args.start
    k1 = nf if args.count == 0 else min(nf, args.start + args.count)

    # Fresh Plotter per frame so the GPU volume texture is rebuilt with the new
    # data each frame (VTK's volume mapper caches scalars across renders, so an
    # in-place update does NOT animate). The process is chunked externally
    # (render_all.sh) to keep the per-process GL-texture leak from accumulating.
    for k in range(k0, k1):
        ft = fts[k]
        i0 = int(np.floor(ft)); i1 = min(i0 + 1, T - 1); f = ft - i0
        cube = (1 - f) * cubes[i0] + f * cubes[i1]

        img = pv.ImageData(dimensions=(N, N, N), spacing=(2 * BOX / (N - 1),) * 3,
                           origin=(-BOX, -BOX, -BOX))
        img["qc"] = cube_to_vol(cube)

        p = pv.Plotter(off_screen=True, window_size=WIN)
        p.set_background("black")
        p.enable_depth_peeling(10)
        p.add_mesh(grid, texture=tex, ambient=0.55, diffuse=0.65, specular=0.0)
        p.add_mesh(grat, color="#3a4654", line_width=0.6, opacity=0.5)
        p.add_volume(img, scalars="qc", cmap="jet", opacity=op, clim=[0, CLIM],
                     shade=False, show_scalar_bar=False)

        drift = np.radians(-args.drift / 2 + args.drift * (k / max(nf - 1, 1)))
        lo = vlon + drift
        d = np.array([np.cos(vlat)*np.cos(lo), np.cos(vlat)*np.sin(lo), np.sin(vlat)])
        p.camera.focal_point = (0, 0, 0)
        p.camera.position = tuple(d * 4.3)
        p.camera.up = (0, 0, 1)
        p.camera.zoom(1.15)

        ts = str(times[i0])[:13].replace("T", "   ") + ":00 UTC"
        p.add_text("Cloud Liquid Water and Ice Mixing Ratio",
                   position=(20, WIN[1] - 42), font_size=16, color="white")
        p.add_text("Valencia Flood   |   Cut-off Low (DANA)   |   October 2024",
                   position=(20, WIN[1] - 74), font_size=11, color="#8fb8d8")
        p.add_text(ts, position=(WIN[0] - 360, 22), font_size=12, color="white")

        out = os.path.join(framedir, (f"pre_{k}.png" if args.preview else f"f{k:04d}.png"))
        p.screenshot(out)
        p.close()
        if args.preview or k % 25 == 0:
            print(f"frame {k+1}/{nf} {ts}", flush=True)
    print("DONE", k0, "->", k1, flush=True)


if __name__ == "__main__":
    main()
