"""
NASA-SVS-style volumetric globe renderer for EAC4 3D methane.

Resamples the (pressure-level, lat, lon) CH4 field into a spherical shell inside
a Cartesian volume, applies the colormap + U-shaped opacity extracted from the
reference CO2 video, renders over a shaded globe with coastlines, and overlays
the date, vertical-exaggeration note and a 'Methane' colorbar (PIL).

  single frame : python render_globe.py --date 2024-01-15 --out frames/test.png
  full sequence: python render_globe.py --all            (resumable, rotates)
"""
import os, sys, glob, argparse, datetime as dt
import numpy as np
import xarray as xr
from scipy.ndimage import map_coordinates
from PIL import Image, ImageDraw, ImageFont

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import pyvista as pv
import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from svs_colormap import rgb_lut_exact, opacity_lut_high as opacity_lut

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, "..", "data_so2"))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
KGKG_TO_PPBV = (28.9644 / 64.066) * 1e9    # SO2 -> ppbv
GAS_TITLE = "Sulfur Dioxide"

# ---- geometry / exaggeration ----
N = 256
SHELL_THICK = 0.20
ZMAX_KM = 16.0                              # volcanic plume reaches the upper trop.
RTOP = 1.0 + SHELL_THICK
VEXAG = round(SHELL_THICK * 6371.0 / ZMAX_KM)
CENTER_FRAC = 0.05                          # near-zero transparent floor
OU_DIST = 0.6
GAMMA = 1.1
CAM_DIST = 4.6
VIEW_ANGLE = 30.0
CAM_LAT = 20.0
# Single event: camera drifts east, following the plume from Ethiopia across Asia
LON_START = 40.0    # Hayli Gubbi, Ethiopia (~40E)
LON_END = 165.0     # across Arabia, India, SE Asia toward the Pacific
FPD = 6             # output frames per 6-hourly step (temporal interpolation)
SIZE = (1920, 1080)

# ---------- fonts ----------
_FONT_CANDIDATES = [
    "/System/Library/Fonts/Helvetica.ttc",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/System/Library/Fonts/SFNSDisplay.ttf",
    "/Library/Fonts/Arial.ttf",
]
def _font(size):
    for p in _FONT_CANDIDATES:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()


def get_range():
    f = os.path.join(DATA, "so2_range.npy")
    if os.path.exists(f):
        lo, hi = np.load(f); return float(lo), float(hi)
    return 0.5, 30.0


def level_heights(levels_hpa):
    return 7.6 * np.log(1000.0 / np.asarray(levels_hpa, float))


def build_sampler(levels_hpa, nlat, nlon):
    ax = np.linspace(-RTOP, RTOP, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    r = np.sqrt(X**2 + Y**2 + Z**2)
    with np.errstate(invalid="ignore", divide="ignore"):
        lat = np.degrees(np.arcsin(np.clip(Z / r, -1, 1)))
        lon = (np.degrees(np.arctan2(Y, X))) % 360.0
    inshell = (r >= 1.0) & (r <= RTOP)
    z_km = (r - 1.0) / SHELL_THICK * ZMAX_KM
    h = level_heights(levels_hpa); order = np.argsort(h)
    lev_frac = np.interp(z_km, h[order], np.arange(len(h))[order])
    lat_idx = (90.0 - lat) * (nlat - 1) / 180.0
    lon_idx = (lon % 360.0) / (360.0 / nlon)
    coords = np.stack([lev_frac[inshell].ravel(),
                       lat_idx[inshell].ravel(),
                       lon_idx[inshell].ravel()])
    return inshell, coords


def sample_volume(data, inshell, coords, fill):
    vals = map_coordinates(data, coords, order=1, mode="grid-wrap")
    vol = np.full((N, N, N), fill, np.float32)
    vol[inshell] = vals
    return vol


def coastline_blocks(radius=1.001):
    try:
        import cartopy.feature as cfeature
        blocks = []
        for geom in cfeature.COASTLINE.geometries():
            lines = geom.geoms if hasattr(geom, "geoms") else [geom]
            for ln in lines:
                xy = np.asarray(ln.coords)
                if len(xy) < 2:
                    continue
                lon = np.radians(xy[:, 0]); lat = np.radians(xy[:, 1])
                pts = np.c_[radius*np.cos(lat)*np.cos(lon),
                            radius*np.cos(lat)*np.sin(lon),
                            radius*np.sin(lat)]
                blocks.append(pv.MultipleLines(pts))
        return blocks
    except Exception as e:
        print("coastlines unavailable:", e); return []


def make_cmap():
    return mcolors.ListedColormap(rgb_lut_exact(256), name="svs")


# ---------- colorbar panel (transparent PNG, drawn once) ----------
def make_colorbar_panel(lo, hi, center_ppbv, path):
    rgb = rgb_lut_exact(256)
    cfrac = (center_ppbv - lo) / (hi - lo)
    alpha = opacity_lut(256, center=cfrac, gamma=GAMMA)
    panel = np.array([12, 30, 34.]) / 255
    comp = rgb * alpha[:, None] + panel * (1 - alpha[:, None])
    fig = plt.figure(figsize=(4.6, 1.25), dpi=100)
    ax = fig.add_axes([0.05, 0.40, 0.90, 0.42])
    ax.imshow(comp[None], aspect="auto", extent=[lo, hi, 0, 1])
    ax.set_yticks([])
    span = hi - lo
    raw = span / 6.0
    mag = 10 ** np.floor(np.log10(raw))
    step = min([1, 2, 2.5, 5, 10], key=lambda m: abs(m * mag - raw)) * mag
    t0 = np.ceil(lo / step) * step
    ticks = list(np.arange(t0, hi + step * 0.5, step))
    ax.set_xticks(ticks)
    if step < 1:
        ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.tick_params(colors="white", labelsize=10, length=4)
    for s in ax.spines.values():
        s.set_color("white"); s.set_linewidth(0.8)
    ax.set_title(GAS_TITLE, color="white", fontsize=15, fontweight="bold", pad=5)
    ax.text(0.5, -0.78, "ppbv", transform=ax.transAxes, ha="center",
            color="white", fontsize=9)
    fig.savefig(path, transparent=True, dpi=100)
    plt.close(fig)
    return Image.open(path).convert("RGBA")


def overlay(arr, date_str, cbar):
    im = Image.fromarray(arr).convert("RGBA")
    W, H = im.size
    d = ImageDraw.Draw(im)
    # date (center-bottom) with shadow
    fd = _font(44)
    tw = d.textlength(date_str, font=fd)
    x = (W - tw) / 2; y = H - 96
    d.text((x+2, y+2), date_str, font=fd, fill=(0, 0, 0, 200))
    d.text((x, y), date_str, font=fd, fill=(255, 255, 255, 255))
    # vexag (bottom-left)
    fv = _font(22)
    d.text((34, H - 52), f"vertical exaggeration: {VEXAG}", font=fv, fill=(235, 235, 235, 255))
    # colorbar panel (bottom-right) over a translucent rounded box
    cw, ch = cbar.size
    px, py = W - cw - 28, H - ch - 24
    box = Image.new("RGBA", im.size, (0, 0, 0, 0))
    ImageDraw.Draw(box).rounded_rectangle([px-6, py-2, px+cw+6, py+ch-6],
                                          radius=10, fill=(0, 0, 0, 150))
    im = Image.alpha_composite(im, box)
    im.alpha_composite(cbar, (px, py))
    return im.convert("RGB")


# ---------- time-series access (single clean 6-hourly file) ----------
_DS = None
def _ds():
    global _DS
    if _DS is None:
        _DS = xr.open_dataset(os.path.join(DATA, "so2_timeseries.nc"))
    return _DS


def day_array(when):
    """`when` is a numpy datetime64 (a valid 6-hourly time); nearest selected."""
    ds = _ds()
    da = ds["so2"].sel(time=np.datetime64(when), method="nearest") * KGKG_TO_PPBV
    levels = np.atleast_1d(ds.pressure_level.values)
    return da.values.astype(np.float32), levels


def all_dates():
    return list(_ds()["time"].values)   # np.datetime64[ns], sorted 6-hourly


# ---------- rendering ----------
def _new_plotter():
    pl = pv.Plotter(off_screen=True, window_size=SIZE)
    pl.set_background("black")
    earth = pv.Sphere(radius=0.999, theta_resolution=180, phi_resolution=180)
    pl.add_mesh(earth, color=(0.42, 0.44, 0.45), smooth_shading=True,
                ambient=0.45, diffuse=0.6, specular=0.05)
    for blk in coastline_blocks(1.001):
        pl.add_mesh(blk, color=(0.15, 0.16, 0.17), line_width=0.6)
    return pl


def fmt_label(when):
    ts = np.datetime64(when, "m").astype("datetime64[m]").astype(object)
    return ts.strftime("%d %b %Y  %H:%M UTC")


def render_single(when, out):
    lo, hi = get_range()
    cfrac = CENTER_FRAC; CENTER_PPBV = lo + cfrac * (hi - lo)
    fill = lo + cfrac * (hi - lo)
    arr, levels = day_array(when)
    inshell, coords = build_sampler(levels, arr.shape[1], arr.shape[2])
    vol = sample_volume(arr, inshell, coords, fill)
    grid = pv.ImageData(dimensions=(N, N, N), spacing=(2*RTOP/(N-1),)*3,
                        origin=(-RTOP,)*3)
    grid["ch4"] = vol.ravel(order="F")
    opac = opacity_lut(256, center=cfrac, gamma=GAMMA) * 255.0
    pl = _new_plotter()
    pl.add_volume(grid, scalars="ch4", cmap=make_cmap(), opacity=opac, clim=(lo, hi),
                  shade=False, opacity_unit_distance=OU_DIST, mapper="smart",
                  show_scalar_bar=False)
    _set_cam(pl, LON_START)
    img = pl.screenshot(return_img=True); pl.close()
    cbar = make_colorbar_panel(lo, hi, CENTER_PPBV, os.path.join(ROOT, "reference", "so2_colorbar.png"))
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    overlay(img, fmt_label(when), cbar).save(out)
    print(f"{when} -> {out}")


def _set_cam(pl, lon_deg):
    el = np.radians(CAM_LAT); az = np.radians(lon_deg)
    d = CAM_DIST
    pl.camera.focal_point = (0, 0, 0)
    pl.camera.position = (d*np.cos(el)*np.cos(az), d*np.cos(el)*np.sin(az), d*np.sin(el))
    pl.camera.up = (0, 0, 1)
    pl.camera.view_angle = VIEW_ANGLE


def render_all(out_dir, fpd=FPD, limit=None, start=0, count=None):
    lo, hi = get_range()
    cfrac = CENTER_FRAC; CENTER_PPBV = lo + cfrac * (hi - lo)
    fill = lo + cfrac * (hi - lo)
    opac = opacity_lut(256, center=cfrac, gamma=GAMMA) * 255.0
    cbar = make_colorbar_panel(lo, hi, CENTER_PPBV,
                               os.path.join(ROOT, "reference", "so2_colorbar.png"))
    dates = all_dates()
    nframes = (len(dates) - 1) * fpd + 1
    if limit:
        nframes = min(nframes, limit)
    os.makedirs(out_dir, exist_ok=True)

    a0, levels = day_array(dates[0])
    inshell, coords = build_sampler(levels, a0.shape[1], a0.shape[2])
    cmap = make_cmap()
    i_end = nframes if count is None else min(nframes, start + count)

    for i in range(start, i_end):
        out = os.path.join(out_dir, f"f{i:04d}.png")
        if os.path.exists(out):
            continue
        frac = i / fpd
        d0 = int(np.floor(frac)); d1 = min(d0 + 1, len(dates) - 1); w = frac - d0
        al, _ = day_array(dates[d0])
        if w > 0 and d1 != d0:
            ah, _ = day_array(dates[d1]); arr = (1 - w) * al + w * ah
        else:
            arr = al
        # fresh plotter + volume each frame (mapper reliably reads current data)
        grid = pv.ImageData(dimensions=(N, N, N), spacing=(2*RTOP/(N-1),)*3, origin=(-RTOP,)*3)
        grid["ch4"] = sample_volume(arr, inshell, coords, fill).ravel(order="F")
        pl = _new_plotter()
        pl.add_volume(grid, scalars="ch4", cmap=cmap, opacity=opac, clim=(lo, hi),
                      shade=False, opacity_unit_distance=OU_DIST, mapper="smart",
                      show_scalar_bar=False)
        lon = LON_START + (LON_END - LON_START) * (i / max(nframes - 1, 1))
        _set_cam(pl, lon)
        img = pl.screenshot(return_img=True)
        pl.close()
        label = fmt_label(dates[min(int(round(frac)), len(dates) - 1)])
        overlay(img, label, cbar).save(out)
        if i % 20 == 0:
            print(f"frame {i}/{nframes}  {label}", flush=True)
    print(f"DONE range [{start},{i_end}) -> {out_dir}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--date", default="2025-11-25T12:00")
    ap.add_argument("--out", default="frames/test.png")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=None)
    a = ap.parse_args()
    if a.all:
        render_all(os.path.join(ROOT, "frames", "seq_so2"), limit=a.limit,
                   start=a.start, count=a.count)
    else:
        out = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
        render_single(np.datetime64(a.date), out)
