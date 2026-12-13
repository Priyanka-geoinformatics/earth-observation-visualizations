"""Globe render helpers (NASA-AMS style) for the Europe heatwave viz:
temperature colour field + terrain texture + dark borders + graticule + atmosphere.
"""
import datetime as dt
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from colormaps import temp_cmap
import config as C

Image.MAX_IMAGE_PIXELS = None
PC = ccrs.PlateCarree()
_TEMP = temp_cmap()
_relief = None
_atmo = {}


def proj_for(cam):
    return ccrs.NearsidePerspective(central_longitude=cam["lon"],
                                    central_latitude=cam["lat"],
                                    satellite_height=cam["height"])


def cam_at(frac):
    a, b = C.CAM0, C.CAM1
    f = frac * frac * (3 - 2 * frac)       # smoothstep
    return {k: a[k] + (b[k] - a[k]) * f for k in ("lon", "lat", "height")}


def make_ax(fig, cam, rect=(0, 0, 1, 1)):
    ax = fig.add_axes(list(rect), projection=proj_for(cam))
    ax.set_global()
    ax.patch.set_facecolor("#05101c")
    try:
        ax.spines["geo"].set_edgecolor("none")
    except Exception:
        pass
    return ax


def load_relief():
    """Global Gray Earth relief, dark, downsampled -> (rgb, extent)."""
    global _relief
    if _relief is not None:
        return _relief
    img = Image.open(C.BASEMAP_TIF).convert("L")
    maxw = 2600
    if img.width > maxw:
        img = img.resize((maxw, int(img.height * maxw / img.width)), Image.BILINEAR)
    g = np.asarray(img, dtype="f4") / 255.0
    rgb = np.empty(g.shape + (3,), "f4")
    rgb[..., 0] = 0.06 + 0.30 * g
    rgb[..., 1] = 0.08 + 0.32 * g
    rgb[..., 2] = 0.12 + 0.34 * g
    _relief = (np.clip(rgb, 0, 1), [-180, 180, -90, 90])
    return _relief


def draw_base(ax):
    rgb, extent = load_relief()
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#07141f", zorder=0)
    ax.imshow(rgb, extent=extent, transform=PC, origin="upper", zorder=1,
              interpolation="bilinear")


def draw_temp(ax, lat, lon, T):
    # MERRA-2 lat is ascending (south first) -> origin lower
    ax.imshow(T, extent=[lon.min(), lon.max(), lat.min(), lat.max()], transform=PC,
              origin="lower", cmap=_TEMP, norm=mcolors.Normalize(C.TEMP_MIN, C.TEMP_MAX),
              alpha=C.TEMP_ALPHA, zorder=2, interpolation="bilinear")


def draw_borders(ax):
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="#14181c",
                   linewidth=0.6, zorder=4, alpha=0.75)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), edgecolor="#1b2026",
                   linewidth=0.45, zorder=4, alpha=0.6)


def draw_graticule(ax):
    gl = ax.gridlines(color="white", alpha=0.10, linewidth=0.4, zorder=3)
    gl.xlocator = plt.FixedLocator(range(-180, 181, 15))
    gl.ylocator = plt.FixedLocator(range(-90, 91, 15))


def _halo(lw=2.4):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=lw, foreground="#060d16")]


def draw_labels(ax, cities=None):
    for name, c in (cities or C.CITIES).items():
        ax.plot(c["lon"], c["lat"], "o", ms=4.2, mfc="#ffffff", mec="#0d1620",
                mew=0.7, transform=PC, zorder=9)
        ax.text(c["lon"] + c["dx"], c["lat"] + c["dy"], name, transform=PC,
                zorder=9, color="white", fontsize=11.5, family="DejaVu Sans",
                path_effects=_halo())


def draw_atmosphere(fig, rect=(0, 0, 1, 1)):
    """Blue atmospheric limb around the globe disk centred in `rect` (figure fraction)."""
    W = int(round(fig.get_figwidth() * fig.dpi))
    H = int(round(fig.get_figheight() * fig.dpi))
    x, y, w, h = rect
    cx = (x + w / 2.0) * W
    cy = (1.0 - (y + h / 2.0)) * H          # imshow origin='upper' -> y flips
    R = min(w * W, h * H) / 2.0
    key = (W, H, round(cx), round(cy), round(R))
    if key not in _atmo:
        yy, xx = np.mgrid[0:H, 0:W].astype("f4")
        r = np.hypot(xx - cx, yy - cy) / R
        halo = np.where(r < 1.0, 0, np.clip(1 - (r - 1.0) / 0.085, 0, 1) ** 1.7 * 0.55)
        outer = np.where(r < 1.0, 0, np.exp(-((r - 1.0) / 0.20) ** 2) * 0.16)
        inner = np.clip((r - 0.94) / 0.06, 0, 1) * np.where(r <= 1.0, 1.0, 0.0) * 0.20
        rgba = np.zeros((H, W, 4), "f4")
        rgba[..., 0], rgba[..., 1], rgba[..., 2] = 0.40, 0.62, 1.0
        rgba[..., 3] = np.clip(halo + outer + inner, 0, 0.8)
        _atmo[key] = rgba
    axg = fig.add_axes([0, 0, 1, 1]); axg.set_axis_off(); axg.set_zorder(20)
    axg.imshow(_atmo[key], origin="upper", aspect="auto", zorder=20)


def draw_title(fig):
    fig.text(0.05, 0.93, "Europe's Record June Heatwave", color="white",
             fontsize=26, family="DejaVu Sans", weight="bold", path_effects=_halo(3))
    fig.text(0.05, 0.895, "June 2026  ·  Western Europe's hottest June on record",
             color="#e6e0cf", fontsize=13.5, family="DejaVu Sans", path_effects=_halo())
    fig.text(0.05, 0.868,
             "2-meter air temperature and 10-meter winds from NASA MERRA-2 reanalysis",
             color="#c9c3b2", fontsize=11, family="DejaVu Sans", path_effects=_halo())


def draw_timestamp(fig, when):
    fig.text(0.05, 0.065, when.strftime("%Y  %B %d"), color="white", fontsize=19,
             family="DejaVu Sans", weight="bold", path_effects=_halo())
    fig.text(0.05, 0.037, when.strftime("%H:%M UTC"), color="#e6e0cf", fontsize=13,
             family="DejaVu Sans", path_effects=_halo())


def add_colorbar(fig):
    cax = fig.add_axes([0.70, 0.085, 0.245, 0.017]); cax.set_zorder(30)
    sm = plt.cm.ScalarMappable(cmap=_TEMP, norm=mcolors.Normalize(C.TEMP_MIN, C.TEMP_MAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="both")
    cb.set_label("2-meter air temperature (degrees Celsius)", color="white",
                 fontsize=11, labelpad=4)
    cb.ax.tick_params(colors="white", labelsize=9)
    cb.outline.set_edgecolor("#9fb0c0"); cb.outline.set_linewidth(0.6)
    fig.text(0.70, 0.138, "——  Winds (10-meter)", color="#f0f0f0",
             fontsize=11, family="DejaVu Sans", path_effects=_halo())
