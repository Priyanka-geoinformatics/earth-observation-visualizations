"""Smoke test: download 2 peak-day granules, read, split rain/snow, render one frame."""
import sys, datetime as dt, earthaccess
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import config as C
import sa_render as R
from sa_data import get_imerg, _index

# 1) fetch a couple of granules around the Oct 8 peak if none present
files, _ = _index()
if len(files) < 2:
    earthaccess.login(strategy="netrc")
    res = earthaccess.search_data(short_name=C.IMERG_SHORT, version=C.IMERG_VER,
                                  temporal=("2026-10-08", "2026-10-08"),
                                  bounding_box=(C.DOMAIN["W"], C.DOMAIN["S"],
                                                C.DOMAIN["E"], C.DOMAIN["N"]))
    print(f"found {len(res)} granules on 2026-10-08; downloading 2 for the test", flush=True)
    # grab two mid-day granules (near the local afternoon peak)
    earthaccess.download(res[24:26], C.IMERG_DIR)
    import importlib, sa_data; importlib.reload(sa_data); from sa_data import get_imerg

# 2) render a frame at the first available granule time
from sa_data import _index as _idx
files, times = _idx()
t = times[0] + dt.timedelta(minutes=15)   # exercise the time-interp path
print("rendering test frame at", t, flush=True)

lat, lon, rain, snow = get_imerg(t)
import numpy as np
print("rain cells:", int(np.isfinite(rain).sum()), " snow cells:", int(np.isfinite(snow).sum()),
      " max rain:", float(np.nanmax(rain)) if np.isfinite(rain).any() else 0.0)

fig = plt.figure(figsize=(16, 9), dpi=120); fig.patch.set_facecolor("black")
ax = R.make_ax(fig)
R.draw_base(ax); R.draw_borders(ax)
R.draw_precip(ax, lat, lon, rain, snow)
R.draw_labels(ax); R.draw_title(fig); R.draw_timestamp(fig, t); R.add_colorbars(fig)
out = C.OUTPUT_DIR + "/test_frame.png"
fig.savefig(out, facecolor="black"); plt.close(fig)
print("WROTE", out, flush=True)
