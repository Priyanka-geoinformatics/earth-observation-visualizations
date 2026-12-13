"""Build data/outlines.png (2880x1440 RGBA, transparent bg, black lines):
world coastlines + country borders (Natural Earth 50m), with India's national
boundary drawn from the official Survey of India shapefile
(India/91/STATE_BOUNDARY, Lambert Conformal Conic) so the India border is authoritative.

Uses cartopy + shapely (no geopandas). The SoI .prj: LCC, central meridian 80,
lat-of-origin 24, standard parallels 12.472944 / 35.172806, false E/N 4e6, WGS84.

Run: conda run -n melissa_viz python -I scripts/make_outlines_soi.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.io import shapereader
from shapely.ops import unary_union
from PIL import Image

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
MISC = os.path.dirname(HERE)
SOI = os.path.join(MISC, "India", "91", "STATE_BOUNDARY.shp")

TEXW, TEXH = 2880, 1440

SOI_CRS = ccrs.LambertConformal(
    central_longitude=80.0, central_latitude=24.0,
    false_easting=4000000.0, false_northing=4000000.0,
    standard_parallels=(12.472944, 35.172806),
    globe=ccrs.Globe(datum="WGS84", ellipse="WGS84"))


def main():
    dpi = 100
    fig = plt.figure(figsize=(TEXW / dpi, TEXH / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1], projection=ccrs.PlateCarree())
    ax.set_global(); ax.set_extent([-180, 180, -90, 90], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="black", linewidth=0.5)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), edgecolor="black", linewidth=0.32)

    try:
        geoms = list(shapereader.Reader(SOI).geometries())
        gtypes = set(g.geom_type for g in geoms)
        print("SoI geom types:", gtypes, "n=", len(geoms), flush=True)
        merged = unary_union(geoms)
        boundary = merged.boundary if "Polygon" in merged.geom_type else merged
        ax.add_geometries([boundary], crs=SOI_CRS, facecolor="none",
                          edgecolor="black", linewidth=0.75)
        print("SoI India national boundary drawn", flush=True)
    except Exception as e:
        print("WARN: SoI boundary failed, Natural Earth only:", e, flush=True)

    ax.patch.set_alpha(0.0); ax.set_axis_off()
    tmp = os.path.join(DATA, "_outlines_raw.png")
    fig.savefig(tmp, dpi=dpi, transparent=True, pad_inches=0)
    plt.close(fig)
    im = Image.open(tmp).convert("RGBA").resize((TEXW, TEXH), Image.LANCZOS)
    im.save(os.path.join(DATA, "outlines.png"))
    os.remove(tmp)
    print("SAVED outlines.png", im.size, flush=True)


if __name__ == "__main__":
    main()
