"""Render a basemap PNG (land / ocean / coastline / borders) for the DANA domain,
to drape on the z=0 floor of the 3-D cloud volume. Extent must match the render.

Run: conda run -n melissa_viz python -I scripts/make_basemap.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "data", "basemap.png")

# must match render_frames.py domain
LON0, LON1 = -10.0, 8.0
LAT0, LAT1 = 32.0, 47.0
PX = 1800  # texture width

fig_w = PX / 150
fig_h = fig_w * (LAT1 - LAT0) / (LON1 - LON0)
fig = plt.figure(figsize=(fig_w, fig_h), dpi=150)
ax = fig.add_axes([0, 0, 1, 1], projection=ccrs.PlateCarree())
ax.set_extent([LON0, LON1, LAT0, LAT1], crs=ccrs.PlateCarree())

ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#0a1a2f")
ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#1c2a1c")
ax.add_feature(cfeature.COASTLINE.with_scale("50m"), edgecolor="#5a7a8a", linewidth=0.8)
ax.add_feature(cfeature.BORDERS.with_scale("50m"), edgecolor="#415141", linewidth=0.5)
ax.add_feature(cfeature.RIVERS.with_scale("50m"), edgecolor="#2a4a6a", linewidth=0.4)

# mark Valencia
ax.plot(-0.376, 39.47, marker="o", ms=5, color="#ff5a3c",
        transform=ccrs.PlateCarree(), zorder=5)

ax.set_axis_off()
fig.savefig(OUT, dpi=150, pad_inches=0, facecolor="#0a1a2f")
print("SAVED", OUT)
