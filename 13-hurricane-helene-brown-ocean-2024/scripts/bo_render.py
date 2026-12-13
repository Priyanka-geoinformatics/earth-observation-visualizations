"""Rendering helpers for the Brown Ocean / Helene visualization (NASA-SVS style)."""
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cartopy.crs as ccrs, cartopy.feature as cfeature
from colormaps import imerg_cmap, soil_cmap, accum_cmap
from bo_data import DOMAIN

Image.MAX_IMAGE_PIXELS = None
BASEMAP_TIF = "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene/data/basemap/GRAY_HR_SR_OB_DR.tif"
OCEAN = "#081524"          # dark blue sea
_base_cache = None

# Full state names (spelled out) at approx label anchors (lon, lat)
STATE_LABELS = {
    "TEXAS": (-99.0, 31.3), "OKLAHOMA": (-97.5, 35.6), "ARKANSAS": (-92.6, 34.8),
    "LOUISIANA": (-92.2, 31.1), "MISSISSIPPI": (-89.7, 32.7), "ALABAMA": (-86.8, 32.7),
    "GEORGIA": (-83.5, 32.7), "FLORIDA": (-81.6, 28.6), "TENNESSEE": (-86.3, 35.8),
    "KENTUCKY": (-85.3, 37.5), "SOUTH CAROLINA": (-80.9, 33.9),
    "NORTH CAROLINA": (-79.6, 35.5), "VIRGINIA": (-78.6, 37.5), "MISSOURI": (-92.5, 38.4),
}
CITIES = {  # a few reference points (full names)
    "Atlanta": (-84.39, 33.75), "Asheville": (-82.55, 35.60),
    "Tallahassee": (-84.28, 30.44), "Charlotte": (-80.84, 35.23),
    "New Orleans": (-90.07, 29.95),
}

def load_basemap():
    """Dark-tinted Gray Earth shaded relief cropped to domain; returns (rgb, extent)."""
    global _base_cache
    if _base_cache is not None:
        return _base_cache
    im = Image.open(BASEMAP_TIF)
    W, H = im.size                      # 21600 x 10800, global EPSG:4326
    ppd_x, ppd_y = W/360.0, H/180.0
    pad = 2.0
    l = int((DOMAIN["W"]-pad+180)*ppd_x); r = int((DOMAIN["E"]+pad+180)*ppd_x)
    t = int((90-(DOMAIN["N"]+pad))*ppd_y); b = int((90-(DOMAIN["S"]-pad))*ppd_y)
    crop = np.asarray(im.crop((l, t, r, b)).convert("L")).astype("f4")/255.0
    # map grayscale relief -> dark terrain ramp (near-black shadows -> muted gray-green highs)
    ramp = mcolors.LinearSegmentedColormap.from_list(
        "terr", ["#0b0d0c", "#1a1f1a", "#2b2f26", "#3d4234", "#4e5442"])
    rgb = ramp(np.clip(crop*1.15, 0, 1))[..., :3]
    ext = [DOMAIN["W"]-pad, DOMAIN["E"]+pad, DOMAIN["S"]-pad, DOMAIN["N"]+pad]
    _base_cache = (rgb, ext)
    return _base_cache

PROJ_CLON, PROJ_CLAT = -86.0, 33.0
def make_ax(fig, sat_h=3.2e6):
    proj = ccrs.NearsidePerspective(central_longitude=PROJ_CLON, central_latitude=PROJ_CLAT,
                                    satellite_height=sat_h)
    ax = fig.add_axes([0, 0, 1, 1], projection=proj)
    ax.patch.set_facecolor(OCEAN)
    ax.set_aspect("equal")
    return ax

def set_camera(ax, clon, clat, width_deg, aspect=16/9):
    """Fill the 16:9 frame centered at (clon,clat), spanning width_deg of longitude."""
    proj = ax.projection
    cx, cy = proj.transform_point(clon, clat, ccrs.PlateCarree())
    x0, _ = proj.transform_point(clon - width_deg/2, clat, ccrs.PlateCarree())
    x1, _ = proj.transform_point(clon + width_deg/2, clat, ccrs.PlateCarree())
    hw = abs(x1 - x0) / 2
    hh = hw / aspect
    ax.set_xlim(cx - hw, cx + hw)
    ax.set_ylim(cy - hh, cy + hh)

def draw_base(ax):
    rgb, ext = load_basemap()
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=OCEAN, zorder=0)
    ax.imshow(rgb, origin="upper", extent=ext, transform=ccrs.PlateCarree(),
              zorder=1, interpolation="bilinear")
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=OCEAN, zorder=4)
    # large inland lakes only, subtle so they don't read as black blobs
    ax.add_feature(cfeature.LAKES.with_scale("110m"), facecolor="#15233a",
                   alpha=0.6, zorder=1)

def draw_soil(ax, lat, lon, soil, alpha=0.78, zorder=2):
    sm = np.ma.masked_invalid(soil)
    return ax.pcolormesh(lon, lat, sm, transform=ccrs.PlateCarree(),
                         cmap=soil_cmap(), vmin=0.03, vmax=0.55,
                         alpha=alpha, shading="auto", zorder=zorder)

def draw_precip(ax, lat, lon, precip, alpha=0.92, zorder=5):
    p = np.ma.masked_where(precip < 0.2, precip)
    norm = mcolors.LogNorm(vmin=0.2, vmax=40)
    return ax.pcolormesh(lon, lat, p, transform=ccrs.PlateCarree(),
                         cmap=imerg_cmap(), norm=norm, alpha=alpha,
                         shading="auto", zorder=zorder)

def draw_borders(ax, zorder=6):
    ax.add_feature(cfeature.STATES.with_scale("50m"), edgecolor="#8a8f96",
                   linewidth=0.5, alpha=0.5, zorder=zorder)
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="#aeb4bb",
                   linewidth=0.6, alpha=0.6, zorder=zorder)

def draw_labels(ax, zorder=8, cities=False):
    for name, (lo, la) in STATE_LABELS.items():
        ax.text(lo, la, name, transform=ccrs.PlateCarree(), fontsize=8.5,
                color="#cfd4da", alpha=0.72, ha="center", va="center",
                family="DejaVu Sans", zorder=zorder,
                path_effects=_pe())
    if cities:
        for name, (lo, la) in CITIES.items():
            ax.plot(lo, la, "o", ms=2.5, color="#e8eaed", transform=ccrs.PlateCarree(), zorder=zorder)
            ax.text(lo, la+0.18, name, transform=ccrs.PlateCarree(), fontsize=7,
                    color="#e8eaed", ha="center", va="bottom", zorder=zorder, path_effects=_pe())

def _pe():
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=1.6, foreground="#000000", alpha=0.6)]

def draw_timestamp(fig, dt, zorder=20):
    return fig.text(0.985, 0.04, dt.strftime("%d %b %Y   %H:%M UTC"),
                    ha="right", va="bottom", color="white", fontsize=17,
                    family="DejaVu Sans Mono", zorder=zorder, path_effects=_pe())

def add_colorbars(fig):
    # rain (right), soil (left) — compact, NASA-style
    ir = imerg_cmap()
    cax1 = fig.add_axes([0.905, 0.12, 0.016, 0.34])
    import matplotlib.colors as c
    n1 = c.LogNorm(vmin=0.2, vmax=40)
    cb1 = fig.colorbar(plt.cm.ScalarMappable(norm=n1, cmap=ir), cax=cax1)
    cb1.set_label("Rain rate (mm / hr)", color="w", fontsize=9)
    _style_cb(cb1)
    cax2 = fig.add_axes([0.055, 0.12, 0.016, 0.34])
    n2 = c.Normalize(vmin=0.03, vmax=0.55)
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=n2, cmap=soil_cmap()), cax=cax2)
    cb2.set_label("Soil moisture (m³/m³)", color="w", fontsize=9)
    cb2.ax.yaxis.set_label_position("left"); cb2.ax.yaxis.set_ticks_position("left")
    _style_cb(cb2)

def _style_cb(cb):
    cb.ax.yaxis.set_tick_params(color="w", labelsize=8)
    plt.setp(plt.getp(cb.ax, "yticklabels"), color="w")
    cb.outline.set_edgecolor("#888")
