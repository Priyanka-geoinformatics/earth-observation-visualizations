"""Rendering helpers (NASA-SVS style) for the Santiago atmospheric-river viz.

Upgrades over the first pass, to match the SVS "Near Real-Time Global Precipitation"
look: smooth glowing translucent precipitation with a soft bloom, a GPM colour scale,
a sweeping day/night terminator, a blue atmospheric limb, and a slow camera push-in.
"""
import datetime as dt
import numpy as np
from PIL import Image
from scipy.ndimage import zoom, gaussian_filter
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from colormaps import imerg_cmap, snow_cmap
import config as C

Image.MAX_IMAGE_PIXELS = None
OCEAN = "#05101c"
PC = ccrs.PlateCarree()

_base_cache = None
_atmo_cache = {}
_RAIN = imerg_cmap()
_SNOW = snow_cmap()


# ------------------------------------------------------------------ camera
def proj_for(cam):
    return ccrs.NearsidePerspective(
        central_longitude=cam["lon"], central_latitude=cam["lat"],
        satellite_height=cam["height"])


def cam_at(frac):
    """Linear interpolation between CAM0 and CAM1 (frac 0..1)."""
    a, b = C.CAM0, C.CAM1
    return {k: a[k] + (b[k] - a[k]) * frac for k in ("lon", "lat", "height")}


def make_ax(fig, cam):
    ax = fig.add_axes([0, 0, 1, 1], projection=proj_for(cam))
    ax.set_global()
    ax.patch.set_facecolor(OCEAN)
    try:
        ax.spines["geo"].set_edgecolor("none")
    except Exception:
        pass
    return ax


# ------------------------------------------------------------------ basemap + day/night
def load_basemap():
    """Dark Gray Earth relief cropped to BASE_DOMAIN. Returns (rgb, extent, lon2d, lat2d)."""
    global _base_cache
    if _base_cache is not None:
        return _base_cache
    B = C.BASE_DOMAIN
    img = Image.open(C.BASEMAP_TIF)
    W, H = img.size
    def px(lon, lat):
        return int((lon + 180) / 360 * W), int((90 - lat) / 180 * H)
    x0, y0 = px(B["W"], B["N"])
    x1, y1 = px(B["E"], B["S"])
    crop = img.crop((x0, y0, x1, y1)).convert("L")
    maxw = 2600
    if crop.width > maxw:
        crop = crop.resize((maxw, int(crop.height * maxw / crop.width)), Image.BILINEAR)
    g = np.asarray(crop, dtype="f4") / 255.0
    rgb = np.empty(g.shape + (3,), "f4")
    rgb[..., 0] = 0.03 + 0.34 * g
    rgb[..., 1] = 0.05 + 0.40 * g
    rgb[..., 2] = 0.09 + 0.46 * g
    rgb = np.clip(rgb, 0, 1)
    h, w = g.shape
    lon = np.linspace(B["W"], B["E"], w)
    lat = np.linspace(B["N"], B["S"], h)          # row 0 = north
    lon2d, lat2d = np.meshgrid(lon, lat)
    extent = [B["W"], B["E"], B["S"], B["N"]]
    _base_cache = (rgb, extent, lon2d, lat2d)
    return _base_cache


def _daynight(lat2d, lon2d, when):
    """Smooth day/night multiplier over the basemap grid (sweeping terminator)."""
    doy = when.timetuple().tm_yday
    frac_h = when.hour + when.minute / 60 + when.second / 3600
    dec = np.radians(23.44) * np.sin(np.radians(360.0 / 365.0 * (doy - 81)))
    sublon = np.radians(-15.0 * (frac_h - 12.0))
    latr, lonr = np.radians(lat2d), np.radians(lon2d)
    cosz = (np.sin(latr) * np.sin(dec) +
            np.cos(latr) * np.cos(dec) * np.cos(lonr - sublon))
    elev = np.degrees(np.arcsin(np.clip(cosz, -1, 1)))
    s = np.clip((elev + C.TERMINATOR_SOFT) / (2 * C.TERMINATOR_SOFT), 0, 1)
    return C.NIGHT_MIN + (1 - C.NIGHT_MIN) * s


def draw_base(ax, when):
    rgb, extent, lon2d, lat2d = load_basemap()
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=OCEAN, zorder=0)
    shaded = rgb * _daynight(lat2d, lon2d, when)[..., None]
    ax.imshow(shaded, extent=extent, transform=PC, origin="upper",
              zorder=1, interpolation="bilinear")


def draw_borders(ax):
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="#8fa2b4",
                   linewidth=0.5, zorder=4, alpha=0.8)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), edgecolor="#64788c",
                   linewidth=0.4, zorder=4, alpha=0.7)


# ------------------------------------------------------------------ precipitation
def _rgba(data, cmap, vmin, vmax, amax, afull, afloor, blur=0.0, amul=1.0):
    fill = np.where(np.isnan(data), 0.0, data).astype("f4")
    if C.UPSAMPLE > 1:
        fill = zoom(fill, C.UPSAMPLE, order=1)
    if blur > 0:
        fill = gaussian_filter(fill, blur)
    t = np.clip((fill - vmin) / (vmax - vmin), 0, 1)
    rgba = cmap(t)
    a = np.clip(fill / afull, 0, 1)
    a = np.where(fill < vmin, 0.0, (afloor + (amax - afloor) * a)) * amul
    rgba[..., 3] = np.clip(a, 0, 1)
    return rgba


def draw_precip(ax, lat, lon, rain, snow):
    extent = [lon[0], lon[-1], lat[0], lat[-1]]
    # soft bloom under the rain
    bloom = _rgba(rain, _RAIN, C.RAIN_MIN, C.RAIN_MAX, C.GLOW_ALPHA, C.ALPHA_FULL,
                  0.0, blur=C.GLOW_SIGMA)
    ax.imshow(bloom, extent=extent, transform=PC, origin="lower", zorder=5,
              interpolation="bilinear")
    # snow (frozen) layer
    snw = _rgba(snow, _SNOW, C.RAIN_MIN, C.RAIN_MAX * 0.6, 0.92, C.ALPHA_FULL * 0.7,
                C.ALPHA_FLOOR)
    ax.imshow(snw, extent=extent, transform=PC, origin="lower", zorder=6,
              interpolation="bilinear")
    # sharp rain on top
    sharp = _rgba(rain, _RAIN, C.RAIN_MIN, C.RAIN_MAX, C.ALPHA_MAX, C.ALPHA_FULL,
                  C.ALPHA_FLOOR)
    ax.imshow(sharp, extent=extent, transform=PC, origin="lower", zorder=7,
              interpolation="bilinear")


# ------------------------------------------------------------------ atmosphere limb
def _atmosphere(W, H):
    if (W, H) in _atmo_cache:
        return _atmo_cache[(W, H)]
    yy, xx = np.mgrid[0:H, 0:W].astype("f4")
    cx, cy, R = W / 2.0, H / 2.0, H / 2.0
    r = np.hypot(xx - cx, yy - cy) / R                 # 1.0 at the globe limb
    halo = np.clip(1 - (r - 1.0) / 0.085, 0, 1) ** 1.7 * 0.55
    halo = np.where(r < 1.0, 0, halo)
    outer = np.exp(-((r - 1.0) / 0.20) ** 2) * 0.16
    outer = np.where(r < 1.0, 0, outer)
    inner = np.clip((r - 0.94) / 0.06, 0, 1) * np.where(r <= 1.0, 1.0, 0.0) * 0.20
    a = np.clip(halo + outer + inner, 0, 0.8)
    rgba = np.zeros((H, W, 4), "f4")
    rgba[..., 0], rgba[..., 1], rgba[..., 2] = 0.40, 0.62, 1.0
    rgba[..., 3] = a
    _atmo_cache[(W, H)] = rgba
    return rgba


def draw_atmosphere(fig):
    W = int(round(fig.get_figwidth() * fig.dpi))
    H = int(round(fig.get_figheight() * fig.dpi))
    axg = fig.add_axes([0, 0, 1, 1]); axg.set_axis_off()
    axg.set_zorder(20)
    axg.imshow(_atmosphere(W, H), origin="upper", aspect="auto", zorder=20)


# ------------------------------------------------------------------ overlays
def _halo(lw=2.4):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=lw, foreground="#060d16")]


def draw_labels(ax):
    for name, c in C.CITIES.items():
        ax.plot(c["lon"], c["lat"], "o", ms=4.5, mfc="#ffffff", mec="#0d1620",
                mew=0.7, transform=PC, zorder=9)
        ax.text(c["lon"] + c["dx"], c["lat"] + c["dy"], name, transform=PC,
                zorder=9, color="white", fontsize=12.5, family="DejaVu Sans",
                path_effects=_halo())


def draw_title(fig):
    fig.text(0.05, 0.93, "Atmospheric River over Central Chile",
             color="white", fontsize=26, family="DejaVu Sans", weight="bold",
             path_effects=_halo(3))
    fig.text(0.05, 0.895, "October 2026  ·  the wettest October on record for Santiago",
             color="#cfe0ef", fontsize=13.5, family="DejaVu Sans", path_effects=_halo())
    fig.text(0.05, 0.868,
             "Precipitation rate from the Global Precipitation Measurement mission (IMERG)",
             color="#9fb6ca", fontsize=11, family="DejaVu Sans", path_effects=_halo())


def draw_timestamp(fig, when):
    local = when + dt.timedelta(hours=C.LOCAL_TZ_OFFSET_H)
    fig.text(0.05, 0.075, when.strftime("%Y  %B %d"), color="white",
             fontsize=19, family="DejaVu Sans", weight="bold", path_effects=_halo())
    fig.text(0.05, 0.047, when.strftime("%H:%M UTC"), color="#cfe0ef",
             fontsize=13, family="DejaVu Sans", path_effects=_halo())
    fig.text(0.05, 0.023, local.strftime("%H:%M ") + C.LOCAL_TZ_LABEL,
             color="#8fb0c8", fontsize=11, family="DejaVu Sans", path_effects=_halo())


def add_colorbars(fig):
    cax = fig.add_axes([0.70, 0.085, 0.245, 0.017]); cax.set_zorder(30)
    sm = plt.cm.ScalarMappable(cmap=_RAIN, norm=mcolors.Normalize(C.RAIN_MIN, C.RAIN_MAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="max")
    cb.set_label("Rain rate (millimeters per hour)", color="white", fontsize=11,
                 labelpad=4)
    cb.ax.tick_params(colors="white", labelsize=9)
    cb.outline.set_edgecolor("#9fb0c0"); cb.outline.set_linewidth(0.6)
    fig.text(0.70, 0.135, "■", color="#eafaff", fontsize=15, path_effects=_halo())
    fig.text(0.722, 0.138, "Snow (frozen precipitation)", color="white",
             fontsize=11, family="DejaVu Sans", path_effects=_halo())
