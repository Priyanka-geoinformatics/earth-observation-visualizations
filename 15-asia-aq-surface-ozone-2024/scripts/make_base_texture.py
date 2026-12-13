"""Build the static globe textures:
  data/base_earth.png  - darkened natural-colour hillshaded Earth (north-up, -180..180)
  data/outlines.png    - thin black coastlines + country borders (RGBA, transparent bg)

Matches the reference video: dim natural Earth with relief, so the ozone overlay pops,
plus crisp "better outlines".

Run: conda run -n melissa_viz python -I scripts/make_base_texture.py
"""
import os
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
TIFF = os.path.join(DATA, "ne_raster", "HYP_50M_SR_W.tif")

TEXW, TEXH = 2880, 1440          # equirectangular texture size (0.125 deg)
DARKEN = 0.62                    # multiply RGB (dim the globe backdrop)
DESAT = 0.15                     # pull toward grey a touch so ozone colours read


def make_base():
    im = Image.open(TIFF).convert("RGB").resize((TEXW, TEXH), Image.LANCZOS)
    a = np.asarray(im).astype("float32") / 255.0          # (H,W,3) north-up, -180..180

    # --- relief (hillshade) map: luminance of the FULL-brightness image, stretched,
    #     used in the renderer to emboss terrain relief into the coloured ozone field ---
    lum = 0.299 * a[..., 0] + 0.587 * a[..., 1] + 0.114 * a[..., 2]
    p2, p98 = np.percentile(lum, 2), np.percentile(lum, 98)
    relief = np.clip((lum - p2) / (p98 - p2 + 1e-6), 0, 1)
    Image.fromarray((relief * 255).astype("uint8")).save(os.path.join(DATA, "relief.png"))
    print("SAVED relief.png")

    # --- dim natural-colour backdrop (shows where ozone is transparent) ---
    grey = a.mean(axis=2, keepdims=True)
    b = a * (1 - DESAT) + grey * DESAT
    b = b * DARKEN
    out = np.clip(b * 255, 0, 255).astype("uint8")
    Image.fromarray(out).save(os.path.join(DATA, "base_earth.png"))
    print("SAVED base_earth.png", out.shape)


def make_outlines():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    dpi = 100
    fig = plt.figure(figsize=(TEXW / dpi, TEXH / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1], projection=ccrs.PlateCarree())
    ax.set_global()
    ax.set_extent([-180, 180, -90, 90], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"),
                   edgecolor="black", linewidth=0.5)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"),
                   edgecolor="black", linewidth=0.35)
    ax.patch.set_alpha(0.0)
    ax.set_axis_off()
    tmp = os.path.join(DATA, "_outlines_raw.png")
    fig.savefig(tmp, dpi=dpi, transparent=True, pad_inches=0)
    plt.close(fig)

    im = Image.open(tmp).convert("RGBA").resize((TEXW, TEXH), Image.LANCZOS)
    im.save(os.path.join(DATA, "outlines.png"))
    os.remove(tmp)
    print("SAVED outlines.png", im.size)


if __name__ == "__main__":
    make_base()
    make_outlines()
