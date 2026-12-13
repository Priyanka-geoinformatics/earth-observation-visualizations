"""Globe render helpers for the North India flood viz (SVS #3850 look):
temperature colour field + terrain + Survey-of-India boundary + graticule +
wind-particle trails + atmosphere + a Daily-Rainfall gauge callout (IMERG).
"""
import os
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patheffects as pe
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
from scipy.interpolate import RegularGridInterpolator
from shapely.ops import unary_union
from colormaps import temp_cmap, rain_cmap
import config as C

Image.MAX_IMAGE_PIXELS = None
PC = ccrs.PlateCarree()
_TEMP = temp_cmap()
_RAIN = rain_cmap()
_relief = None
_atmo = {}
_soi = None
_landmask = None

# NOTE: in this environment (matplotlib 3.11 / cartopy 0.26 / numpy 2.5) cartopy's
# img_transform regrid segfaults, so we never imshow a PlateCarree image onto the
# globe. Instead draw_globe() warps fields into the projection's own coordinates by
# inverse-sampling (pyproj transform_points), then imshow in projected coords.
WARP_RES = 1150                  # globe-warp grid (speed); upsampled by imshow, ~no visible loss
OCEAN_RGB = (0.62, 0.76, 0.82)   # pale cyan ocean, as on SVS #3850

# Survey of India Lambert Conformal Conic (from STATE_BOUNDARY.prj)
SOI_CRS = ccrs.LambertConformal(
    central_longitude=80.0, central_latitude=24.0,
    false_easting=4_000_000.0, false_northing=4_000_000.0,
    standard_parallels=(12.472944, 35.172806),
    globe=ccrs.Globe(datum="WGS84", ellipse="WGS84"))


# ---------------- projection / camera ----------------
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


# ---------------- base layers ----------------
def load_relief():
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


def _land_mask():
    """Global land boolean raster (lat 90->-90, lon -180->180), built once & cached."""
    global _landmask
    if _landmask is not None:
        return _landmask
    cache = C.DATA + "/landmask_3600x1800.npy"
    if os.path.exists(cache):
        _landmask = np.load(cache)
        return _landmask
    W, H = 3600, 1800
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1], projection=PC)
    ax.set_global(); ax.set_extent([-180, 180, -90, 90], crs=PC)
    ax.set_facecolor("black")
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="white", edgecolor="none")
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())      # row 0 = top = +90 lat
    plt.close(fig)
    mask = buf[..., 0] > 127
    if mask.shape != (H, W):
        from PIL import Image as _I
        mask = np.asarray(_I.fromarray(mask.astype("u1") * 255).resize((W, H))) > 127
    np.save(cache, mask)
    _landmask = mask
    return _landmask


def _warp_grid(ax, res=WARP_RES):
    """Inverse-project a res x res grid covering the globe disk -> lon/lat + extent.

    Off-disk pixels come back non-finite; that is our disk/alpha mask.
    """
    proj = ax.projection
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    xs = np.linspace(x0, x1, res); ys = np.linspace(y1, y0, res)   # origin upper
    X, Y = np.meshgrid(xs, ys)
    ll = PC.transform_points(proj, X.ravel(), Y.ravel())
    lon = ll[:, 0].reshape(res, res); lat = ll[:, 1].reshape(res, res)
    return lon, lat, [x0, x1, y0, y1]


def draw_globe(ax, lat_src, lon_src, T):
    """One safe imshow: pale-cyan ocean + relief-shaded land tinted by temperature."""
    lon, lat, extent = _warp_grid(ax)
    res = lon.shape[0]
    disk = np.isfinite(lon) & np.isfinite(lat)
    loni = np.where(disk, lon, 0.0); lati = np.where(disk, lat, 0.0)

    # --- sample relief (equirect -180..180 / 90..-90) ---
    rgb, _ = load_relief(); Hr, Wr = rgb.shape[:2]
    rx = ((loni + 180.0) / 360.0 * Wr).astype(int) % Wr
    ry = np.clip(((90.0 - lati) / 180.0 * Hr).astype(int), 0, Hr - 1)
    relief = rgb[ry, rx]                                   # (res,res,3)

    # --- sample land mask ---
    lm = _land_mask(); Hm, Wm = lm.shape
    mx = ((loni + 180.0) / 360.0 * Wm).astype(int) % Wm
    my = np.clip(((90.0 - lati) / 180.0 * Hm).astype(int), 0, Hm - 1)
    land = lm[my, mx] & disk

    # --- sample temperature (MERRA grid) ---
    fT = RegularGridInterpolator((lat_src, lon_src), T, bounds_error=False,
                                 fill_value=None)          # extrapolate at edges
    q = np.column_stack([np.clip(lati.ravel(), lat_src.min(), lat_src.max()),
                         np.clip(loni.ravel(), lon_src.min(), lon_src.max())])
    tv = fT(q).reshape(res, res)
    norm = mcolors.Normalize(C.TEMP_MIN, C.TEMP_MAX)
    temp_rgb = _TEMP(norm(tv))[..., :3]

    # --- compose ---
    out = np.zeros((res, res, 4), "f4")
    a = C.TEMP_ALPHA
    land_rgb = relief * (1 - a) + temp_rgb * a
    ocean_rgb = np.array(OCEAN_RGB, "f4")
    body = np.where(land[..., None], land_rgb, ocean_rgb)
    out[..., :3] = body
    out[..., 3] = disk.astype("f4")
    ax.imshow(out, extent=extent, transform=ax.projection, origin="upper",
              zorder=2, interpolation="bilinear")


def draw_rain_overlay(ax, lat_src, lon_src, rain):
    """Composite the IMERG rain field over the globe: GPM rain palette with an
    intensity-ramped alpha so dry air stays clear and the monsoon core glows."""
    lon, lat, extent = _warp_grid(ax)
    res = lon.shape[0]
    disk = np.isfinite(lon) & np.isfinite(lat)
    loni = np.where(disk, lon, 0.0); lati = np.where(disk, lat, 0.0)

    fR = RegularGridInterpolator((lat_src, lon_src), rain, bounds_error=False,
                                 fill_value=0.0)
    q = np.column_stack([np.clip(lati.ravel(), lat_src.min(), lat_src.max()),
                         np.clip(loni.ravel(), lon_src.min(), lon_src.max())])
    rv = fR(q).reshape(res, res)

    lo_, hi_ = C.RAIN_FIELD_MIN, C.RAIN_FIELD_VMAX
    norm = mcolors.Normalize(lo_, hi_)
    rgba = _RAIN(norm(np.clip(rv, 0, hi_))).astype("f4")
    t = np.clip((rv - lo_) / (hi_ - lo_), 0, 1)
    alpha = np.sqrt(t) * C.RAIN_ALPHA                       # ramp up fast, then ease
    rgba[..., 3] = np.where(disk, alpha, 0.0)
    ax.imshow(rgba, extent=extent, transform=ax.projection, origin="upper",
              zorder=6, interpolation="bilinear")


def _soi_geoms():
    """Cached Survey-of-India national boundary (+ internal state lines)."""
    global _soi
    if _soi is None:
        try:
            geoms = list(shpreader.Reader(C.SOI_SHP).geometries())
            merged = unary_union(geoms)
            national = merged.boundary if "Polygon" in merged.geom_type else merged
            states = unary_union([g.boundary for g in geoms])
            # simplify (LCC metres) so cartopy isn't re-projecting full detail every frame
            national = national.simplify(2500)
            states = states.simplify(2500)
            _soi = (national, states)
        except Exception as e:
            print("WARN: SoI boundary load failed:", e, flush=True)
            _soi = (None, None)
    return _soi


def draw_borders(ax):
    # world coastlines + country borders (context); 110m = far fewer vertices to reproject
    ax.add_feature(cfeature.COASTLINE.with_scale("110m"), edgecolor="#14181c",
                   linewidth=0.6, zorder=4, alpha=0.75)
    ax.add_feature(cfeature.BORDERS.with_scale("110m"), edgecolor="#1b2026",
                   linewidth=0.45, zorder=4, alpha=0.55)
    # authoritative India boundary from Survey of India
    national, states = _soi_geoms()
    if states is not None:
        ax.add_geometries([states], crs=SOI_CRS, facecolor="none",
                          edgecolor="#1b2026", linewidth=0.35, zorder=4, alpha=0.5)
    if national is not None:
        ax.add_geometries([national], crs=SOI_CRS, facecolor="none",
                          edgecolor="#0f1216", linewidth=0.8, zorder=5, alpha=0.9)


def draw_graticule(ax):
    gl = ax.gridlines(color="white", alpha=0.10, linewidth=0.4, zorder=3)
    gl.xlocator = plt.FixedLocator(range(-180, 181, 15))
    gl.ylocator = plt.FixedLocator(range(-90, 91, 15))


# ---------------- labels / chrome ----------------
def _halo(lw=2.4):
    return [pe.withStroke(linewidth=lw, foreground="#060d16")]


def draw_labels(ax, cities=None):
    for name, c in (cities or C.CITIES).items():
        ax.plot(c["lon"], c["lat"], "o", ms=4.2, mfc="#ffffff", mec="#0d1620",
                mew=0.7, transform=PC, zorder=9)
        ax.text(c["lon"] + c["dx"], c["lat"] + c["dy"], name, transform=PC,
                zorder=9, color="white", fontsize=11.5, family="DejaVu Sans",
                path_effects=_halo())


def draw_atmosphere(fig, rect=(0, 0, 1, 1)):
    W = int(round(fig.get_figwidth() * fig.dpi))
    H = int(round(fig.get_figheight() * fig.dpi))
    x, y, w, h = rect
    cx = (x + w / 2.0) * W
    cy = (1.0 - (y + h / 2.0)) * H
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
    fig.text(0.05, 0.93, C.TITLE, color="white", fontsize=26, family="DejaVu Sans",
             weight="bold", path_effects=_halo(3))
    fig.text(0.05, 0.895, C.SUBTITLE, color="#e6e0cf", fontsize=13.0,
             family="DejaVu Sans", path_effects=_halo())
    fig.text(0.05, 0.868, C.CREDIT, color="#c9c3b2", fontsize=10.5,
             family="DejaVu Sans", path_effects=_halo())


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


def add_rain_colorbar(fig):
    cax = fig.add_axes([0.70, 0.205, 0.245, 0.017]); cax.set_zorder(30)
    sm = plt.cm.ScalarMappable(cmap=_RAIN,
                               norm=mcolors.Normalize(C.RAIN_FIELD_MIN, C.RAIN_FIELD_VMAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="max")
    cb.set_label("Rainfall on the globe (millimeters per day)", color="white",
                 fontsize=11, labelpad=4)
    cb.ax.tick_params(colors="white", labelsize=9)
    cb.outline.set_edgecolor("#9fb0c0"); cb.outline.set_linewidth(0.6)


# ---------------- rainfall gauge callout (3850 style) ----------------
def _lonlat_to_fig(fig, ax, lon, lat):
    try:
        xy = ax.projection.transform_point(lon, lat, PC)
        if not np.all(np.isfinite(xy)):
            return None
        disp = ax.transData.transform(xy)
        return fig.transFigure.inverted().transform(disp)
    except Exception:
        return None


def draw_rain_gauge(fig, ax, value):
    """Vertical Daily-Rainfall bar on the left, wired to a box on the globe."""
    GX, GW = 0.085, 0.022           # bar left / width (figure fraction)
    GY0, GY1 = 0.30, 0.68           # bar bottom / top
    vmax = C.RAIN_VMAX
    frac = float(np.clip(value / vmax, 0, 1))
    ytop = GY0 + frac * (GY1 - GY0)

    ov = fig.add_axes([0, 0, 1, 1]); ov.set_axis_off()
    ov.set_xlim(0, 1); ov.set_ylim(0, 1); ov.set_zorder(31)

    # on-globe callout box
    mk = C.GAUGE_MARK
    hw = 1.0
    bx = [mk["lon"] - hw, mk["lon"] + hw, mk["lon"] + hw, mk["lon"] - hw, mk["lon"] - hw]
    by = [mk["lat"] - hw, mk["lat"] - hw, mk["lat"] + hw, mk["lat"] + hw, mk["lat"] - hw]
    ax.plot(bx, by, color="white", linewidth=1.6, transform=PC, zorder=10,
            path_effects=_halo(2.6))

    # connector lines gauge -> box corners
    pbox = _lonlat_to_fig(fig, ax, mk["lon"], mk["lat"])
    if pbox is not None:
        for gy in (GY1, GY0):
            ov.plot([GX + GW, pbox[0]], [gy, pbox[1]], color="white",
                    linewidth=1.1, alpha=0.85, zorder=31,
                    path_effects=_halo(2.2), solid_capstyle="round")

    # gauge frame + ticks
    ov.add_patch(plt.Rectangle((GX, GY0), GW, GY1 - GY0, fill=False,
                 edgecolor="white", linewidth=1.4, zorder=32))
    ticks = np.arange(0, vmax + 1e-6, C.RAIN_TICK)
    for tv in ticks:
        ty = GY0 + (tv / vmax) * (GY1 - GY0)
        ov.plot([GX - 0.006, GX], [ty, ty], color="white", linewidth=1.2, zorder=32)
        ov.text(GX - 0.010, ty, f"{int(tv)}", color="white", fontsize=11.5,
                ha="right", va="center", family="DejaVu Sans", path_effects=_halo(2.2))
    # filled bar
    ov.add_patch(plt.Rectangle((GX, GY0), GW, ytop - GY0, facecolor="#eaf2ff",
                 edgecolor="none", alpha=0.95, zorder=31))
    # current-value readout
    ov.text(GX + GW + 0.008, ytop, f"{value:.0f}", color="#eaf2ff", fontsize=12.5,
            ha="left", va="center", weight="bold", family="DejaVu Sans",
            path_effects=_halo(2.4), zorder=33)
    # caption
    ov.text(GX + GW / 2, GY0 - 0.045, "Daily Rainfall", color="white", fontsize=14,
            ha="center", va="top", weight="bold", family="DejaVu Sans",
            path_effects=_halo(2.6))
    ov.text(GX + GW / 2, GY0 - 0.082, "(millimeters per day)", color="#e6e0cf",
            fontsize=11, ha="center", va="top", family="DejaVu Sans",
            path_effects=_halo(2.2))
