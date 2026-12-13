#!/usr/bin/env python3
"""Render a GRACE-FO drought-indicator map frame, styled after NASA SVS #5574."""
import sys, json, datetime
import numpy as np
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import PathPatch, FancyBboxPatch, Rectangle
from matplotlib.path import Path
from shapely.geometry import shape

# ---- palette sampled from the NASA video legend (low percentile -> high) ----
COLORS = ["#590602", "#ce1d10", "#f3a52e", "#f4d280", "#ffff45",
          "#b2b2b2",
          "#c3f6fe", "#7fccf8", "#437cf6", "#0917ec", "#080580"]
BOUNDS = [0, 2, 5, 10, 20, 30, 70, 80, 90, 95, 98, 100]
LEGEND = [  # top -> bottom (wettest -> driest), (label, color)
    ("Exceptionally Wet", "#080580"), ("Extremely Wet", "#0917ec"),
    ("Severely Wet", "#437cf6"), ("Moderately Wet", "#7fccf8"),
    ("Abnormally Wet", "#c3f6fe"), ("Normal", "#b2b2b2"),
    ("Abnormally Dry", "#ffff45"), ("Moderate Drought", "#f4d280"),
    ("Severe Drought", "#f3a52e"), ("Extreme Drought", "#ce1d10"),
    ("Exceptional Drought", "#590602")]
VAR_TITLE = {"gws": "Groundwater Storage",
             "rtzsm": "Root Zone Soil Moisture",
             "sfsm": "Surface Soil Moisture"}

OCEAN = "#242424"; LAND = "#484848"; PANEL = "#565656"

def geom_to_patch(geom, **kw):
    """Shapely (Multi)Polygon -> matplotlib PathPatch (handles holes)."""
    polys = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
    verts, codes = [], []
    for poly in polys:
        for ring in [poly.exterior, *poly.interiors]:
            xy = np.asarray(ring.coords)
            verts.extend(xy)
            codes.append(Path.MOVETO)
            codes.extend([Path.LINETO] * (len(xy) - 2))
            codes.append(Path.CLOSEPOLY)
    return PathPatch(Path(verts, codes), **kw)

def render(var, date_str, out_path):
    tif = f"data/{var}_perc_0125deg_US_{date_str}.tif"
    with rasterio.open(tif) as ds:
        a = ds.read(1).astype(float)
        b = ds.bounds
    a = np.ma.masked_where(a < 0, a)  # mask nodata (-999)
    extent = [b.left, b.right, b.bottom, b.top]

    cmap = ListedColormap(COLORS); cmap.set_bad(alpha=0)
    norm = BoundaryNorm(BOUNDS, cmap.N)

    EXT = [-127.5, -66.5, 23.0, 51.5]  # map view (lon/lat)
    fig = plt.figure(figsize=(16, 9), dpi=120)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor(OCEAN)
    ax.set_xlim(EXT[0], EXT[1]); ax.set_ylim(EXT[2], EXT[3])
    ax.set_aspect(1 / np.cos(np.deg2rad(37.5)))  # quasi-equal-area look
    ax.axis("off")

    # land context fill + country/state lines
    countries = json.load(open("basemap/ne_countries.geojson"))
    for f in countries["features"]:
        g = shape(f["geometry"])
        ax.add_patch(geom_to_patch(g, facecolor=LAND, edgecolor="#2e2e2e",
                                   linewidth=0.5, zorder=1))
    # data layer (blocky, like NASA)
    ax.imshow(a, extent=extent, origin="upper", cmap=cmap, norm=norm,
              interpolation="nearest", zorder=2)
    # state boundaries on top
    states = json.load(open("basemap/us-states.geojson"))
    for f in states["features"]:
        ax.add_patch(geom_to_patch(shape(f["geometry"]), facecolor="none",
                                   edgecolor="black", linewidth=0.9, zorder=3))

    # date stamp (top-right)
    d = datetime.datetime.strptime(date_str, "%Y%m%d")
    ax.text(0.845, 0.93, d.strftime("%-d %b %Y").upper(),
            transform=ax.transAxes, ha="center", va="center",
            color="white", fontsize=26, fontweight="bold", zorder=5)

    # legend panel (bottom-right)
    lx, ly, lw, lh = 0.80, 0.03, 0.185, 0.56
    ax.add_patch(FancyBboxPatch((lx, ly), lw, lh, transform=ax.transAxes,
                 boxstyle="round,pad=0.008,rounding_size=0.015",
                 facecolor=PANEL, edgecolor="none", alpha=0.9, zorder=4))
    ax.text(lx + 0.012, ly + lh - 0.04, VAR_TITLE[var], transform=ax.transAxes,
            color="white", fontsize=15, fontweight="bold", zorder=5)
    n = len(LEGEND); top = ly + lh - 0.11; step = (top - ly - 0.02) / (n - 1)
    sw, sh = 0.032, step * 0.62
    for i, (lab, col) in enumerate(LEGEND):
        yy = top - i * step
        ax.add_patch(Rectangle((lx + 0.012, yy - sh / 2), sw, sh,
                     transform=ax.transAxes, facecolor=col,
                     edgecolor="#333", linewidth=0.4, zorder=5))
        ax.text(lx + 0.012 + sw + 0.008, yy, lab, transform=ax.transAxes,
                color="white", fontsize=10.5, va="center", zorder=5)

    fig.savefig(out_path, dpi=120, facecolor=OCEAN)
    plt.close(fig)
    print("wrote", out_path)

if __name__ == "__main__":
    var = sys.argv[1] if len(sys.argv) > 1 else "gws"
    date_str = sys.argv[2] if len(sys.argv) > 2 else "20261102"
    out = sys.argv[3] if len(sys.argv) > 3 else f"frame_{var}_{date_str}.png"
    render(var, date_str, out)
