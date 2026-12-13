import sys, datetime as dt, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
sys.path.insert(0, "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene/scripts")
import bo_render as R
from bo_data import get_imerg, get_wind, get_soil

t = dt.datetime(2024, 9, 27, 6, 0)
fig = plt.figure(figsize=(16, 9), dpi=120); fig.patch.set_facecolor("black")
ax = R.make_ax(fig)
R.draw_base(ax)

la, lo, soil = get_soil(t);           R.draw_soil(ax, la, lo, soil)
R.draw_borders(ax)
la, lo, p = get_imerg(t);             R.draw_precip(ax, la, lo, p)

# wind streamlines
wla, wlo, U, V = get_wind(t)
spd = np.hypot(U, V)
lw = 0.4 + 2.2*np.clip(spd/18, 0, 1)
ax.streamplot(wlo, wla, U, V, transform=ccrs.PlateCarree(), density=2.2,
              linewidth=lw, color="#e8ecf2", arrowsize=0.6, arrowstyle="-|>",
              zorder=7)

R.draw_labels(ax, cities=True)
R.draw_timestamp(fig, t)
R.add_colorbars(fig)
fig.text(0.5, 0.95, "Hurricane Helene — The Brown Ocean Effect", ha="center",
         va="top", color="white", fontsize=22, family="DejaVu Sans")
fig.text(0.5, 0.915, "IMERG rain · SMAP soil moisture · MERRA-2 winds", ha="center",
         va="top", color="#b8c0cc", fontsize=12)
out = f"{PROJ}/frames/HERO_helene.png"
fig.savefig(out, facecolor="black"); print("saved", out)
