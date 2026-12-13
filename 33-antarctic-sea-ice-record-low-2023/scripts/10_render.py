#!/usr/bin/env python
"""Render the Antarctic sea-ice melt-season frames (South Polar Stereographic).

Frame plan (30 fps):
  title card  -> 60 frames
  each day    -> 2 frames (~15 days/sec)
  21 Feb 2023 record-low day -> extra hold
  end card    -> 90 frames (freeze on the minimum)

PNG frames -> frames/f%05d.png ; encode with 11_encode.sh.
"""
import sys, datetime as dt
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.font_manager as fm
import cartopy.feature as cfeature
import cartopy.crs as ccrs
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sic_common import daily_files, read_conc, SIC_CRS

BASE   = Path(__file__).resolve().parent.parent / "data"
FRAMES = Path(__file__).resolve().parent.parent / "frames"
FRAMES.mkdir(exist_ok=True)

FPS          = 30
DAY_FRAMES   = 2
TITLE_FRAMES = 60
MIN_HOLD     = 45
END_FRAMES   = 90

BG     = "#05060c"      # near-black backdrop
OCEAN  = "#071320"      # deep polar ocean
LANDC  = "#333b49"      # cool slate continent
EDGEC  = "#ffc24d"      # 1991-2020 median ice edge (warm amber)
A2023  = "#49e0ff"      # 2023 glacial-cyan accent
BAND   = "#45546e"
INK    = "#eef5ff"
MUTE   = "#93a6c2"
ALARM  = "#ff5a5f"      # record-low warning

# ice concentration colormap: 15% deep teal -> 100% luminous white
ICE = LinearSegmentedColormap.from_list(
    "ice", ["#0a3350", "#1f6d99", "#49b8de", "#b8e8f7", "#ffffff"])

def _backdrop(h=540, w=960):
    """Soft radial gradient: deep blue glow near the map, fading to near-black."""
    yy, xx = np.mgrid[0:h, 0:w]
    cy, cx = h * 0.46, w * 0.34                      # bias toward the map
    r = np.sqrt(((xx - cx) / (w * 0.72)) ** 2 + ((yy - cy) / (h * 0.72)) ** 2)
    v = np.clip(1.0 - 0.55 * r ** 1.6, 0.35, 1.0)[..., None]
    glow = np.array([12, 22, 38]) / 255.0            # deep-blue glow
    base = np.array([5, 6, 12]) / 255.0              # BG
    return np.clip(v * glow + (1 - v) * base, 0, 1)

VIGN = _backdrop()

def _load():
    d = np.load(BASE / "series.npz", allow_pickle=True)
    dates = [dt.date.fromisoformat(s) for s in d["dates"]]
    shape = tuple(int(v) for v in d["edge_shape"])
    edge  = np.unpackbits(d["edge_med"])[:np.prod(shape)].reshape(shape).astype(bool)
    return (dates, d["act_extent"], d["clim_med"], d["clim_lo"], d["clim_hi"],
            edge, d["x"], d["y"])

def main():
    dates, act, cmed, clo, chi, edge, x, y = _load()
    files = daily_files(BASE / "actual")
    imin  = int(np.nanargmin(act))
    xv, yv = np.arange(len(dates)), act

    land  = cfeature.NaturalEarthFeature("physical", "land", "50m")
    coast = cfeature.NaturalEarthFeature("physical", "coastline", "50m")

    counter = [0]
    def save(fig):
        fig.savefig(FRAMES / f"f{counter[0]:05d}.png", dpi=100, facecolor=BG)
        counter[0] += 1

    def frame(i, fade=0.0, end=False):
        conc = read_conc(files[dates[i]])
        ice  = np.where(conc >= 0.15, conc, np.nan)

        fig = plt.figure(figsize=(16, 9), dpi=100)
        fig.patch.set_facecolor(BG)

        bg = fig.add_axes([0, 0, 1, 1], zorder=-10); bg.axis("off")
        bg.imshow(VIGN, extent=[0, 1, 0, 1], aspect="auto",
                  interpolation="bilinear", zorder=-10)

        ax = fig.add_axes([0.02, 0.17, 0.62, 0.80], projection=SIC_CRS)
        ax.set_facecolor(OCEAN)
        ax.set_extent([-180, 180, -90, -48], ccrs.PlateCarree())
        ax.add_feature(land, facecolor=LANDC, edgecolor="none", zorder=1)
        ax.add_feature(coast, facecolor="none", edgecolor="#6a7688",
                       linewidth=0.4, zorder=4)
        ax.gridlines(color="#ffffff", alpha=0.07, linewidth=0.5)
        ax.pcolormesh(x, y, ice, cmap=ICE, vmin=0.15, vmax=1.0,
                      shading="nearest", transform=SIC_CRS, zorder=2)
        ax.contour(x, y, edge[i].astype(float), levels=[0.5], colors=[EDGEC],
                   linewidths=1.6, transform=SIC_CRS, zorder=3)

        # ---- readout panel (right) ----
        d = dates[i]
        fig.text(0.66, 0.90, "ANTARCTIC SEA ICE", color=INK, fontsize=26,
                 fontweight="bold", family="DejaVu Sans")
        fig.text(0.66, 0.855, "Summer 2022–23 — record low",
                 color=MUTE, fontsize=15)
        fig.text(0.66, 0.74, d.strftime("%d %B %Y"), color=INK, fontsize=22,
                 fontweight="bold")
        fig.text(0.66, 0.66, "Sea Ice Extent", color=MUTE, fontsize=13)
        fig.text(0.66, 0.60, f"{act[i]:.2f}", color=A2023, fontsize=46,
                 fontweight="bold")
        fig.text(0.815, 0.605, "million\nsquare km", color=MUTE, fontsize=12)
        if np.isfinite(cmed[i]):
            diff = cmed[i] - act[i]
            fig.text(0.66, 0.53,
                     f"{diff:.2f} million km² below the\n1991–2020 median",
                     color=MUTE, fontsize=13)
        # legend chips
        fig.text(0.66, 0.46, "―", color=EDGEC, fontsize=18, fontweight="bold")
        fig.text(0.685, 0.465, "1991–2020 median ice edge", color=MUTE, fontsize=12)

        if i == imin or end:
            fig.text(0.66, 0.39, "RECORD LOW", color=ALARM, fontsize=20,
                     fontweight="bold")
            fig.text(0.66, 0.35, "lowest Antarctic sea-ice extent\nin the satellite record (since 1979)",
                     color=MUTE, fontsize=12)

        # ---- bottom extent chart ----
        cax = fig.add_axes([0.07, 0.06, 0.86, 0.085])
        cax.set_facecolor("none")
        cax.fill_between(xv, clo, chi, color=BAND, alpha=0.25, lw=0,
                         label="1991–2020 range")
        cax.plot(xv, cmed, color=EDGEC, lw=1.3, ls="--", label="median")
        cax.plot(xv[:i + 1], act[:i + 1], color=A2023, lw=2.2, label="2023")
        cax.plot(xv[i], act[i], "o", color=A2023, ms=7,
                 markeredgecolor="white", markeredgewidth=0.8)
        cax.set_xlim(0, len(dates) - 1)
        lo = np.nanmin(clo); hi = np.nanmax(chi)
        cax.set_ylim(lo - 0.5, hi + 0.5)
        # month ticks
        ticks = [j for j, dd in enumerate(dates) if dd.day == 1]
        cax.set_xticks(ticks)
        cax.set_xticklabels([dates[j].strftime("%b") for j in ticks],
                            color=MUTE, fontsize=10)
        cax.tick_params(axis="y", colors=MUTE, labelsize=9)
        for s in cax.spines.values():
            s.set_color("#2a3650")
        cax.set_ylabel("million km²", color=MUTE, fontsize=10)
        cax.grid(True, color="#ffffff", alpha=0.05)

        fig.text(0.07, 0.015, "Data: NSIDC-0051 v2 passive-microwave sea-ice "
                 "concentration (NASA/NSIDC)  ·  25 km South Polar Stereographic",
                 color="#5d6f8c", fontsize=9)

        if fade > 0:                       # fade to/from black, above everything
            ov = fig.add_axes([0, 0, 1, 1], zorder=1000); ov.axis("off")
            ov.set_facecolor("none")
            ov.add_patch(plt.Rectangle((0, 0), 1, 1, color=BG, alpha=fade,
                                       transform=ov.transAxes))
        return fig

    def title_card(black=0.0):
        """Self-contained title card (no dashboard underneath)."""
        fig = plt.figure(figsize=(16, 9), dpi=100)
        fig.patch.set_facecolor(BG)
        bg = fig.add_axes([0, 0, 1, 1], zorder=-10); bg.axis("off")
        bg.imshow(VIGN, extent=[0, 1, 0, 1], aspect="auto",
                  interpolation="bilinear", zorder=-10)
        fig.text(0.5, 0.60, "ANTARCTIC SEA ICE", color=INK, fontsize=58,
                 fontweight="bold", ha="center", va="center")
        fig.text(0.5, 0.515, "The record-low summer of 2022–23", color=A2023,
                 fontsize=26, ha="center", va="center")
        # thin rule
        rule = fig.add_axes([0.37, 0.485, 0.26, 0.002]); rule.axis("off")
        rule.axhline(0.5, color=EDGEC, lw=1.4)
        fig.text(0.5, 0.42, "Daily passive-microwave sea-ice extent  ·  "
                 "1991–2020 median for reference", color=MUTE, fontsize=14,
                 ha="center", va="center")
        fig.text(0.5, 0.05, "Data: NSIDC-0051 v2 (NASA/NSIDC)  ·  "
                 "25 km South Polar Stereographic", color="#5d6f8c", fontsize=11,
                 ha="center", va="center")
        if black > 0:
            ov = fig.add_axes([0, 0, 1, 1], zorder=1000); ov.axis("off")
            ov.add_patch(plt.Rectangle((0, 0), 1, 1, color=BG, alpha=black,
                                       transform=ov.transAxes))
        return fig

    # title card: fade in (12) -> hold (36) -> fade out to black (12)
    FIN, HOLD, FOUT = 12, 36, 12
    for k in range(FIN):
        fig = title_card(black=1.0 - k / (FIN - 1)); save(fig); plt.close(fig)
    for _ in range(HOLD):
        fig = title_card(black=0.0); save(fig); plt.close(fig)
    for k in range(FOUT):
        fig = title_card(black=k / (FOUT - 1)); save(fig); plt.close(fig)
    print("title card done", flush=True)

    # melt season (dashboard fades up from black over the first 12 frames)
    for i in range(len(dates)):
        reps = DAY_FRAMES + (MIN_HOLD if i == imin else 0)
        if i == 0:
            for k in range(12):          # fade dashboard in from black
                fig = frame(0, fade=1.0 - k / 11); save(fig); plt.close(fig)
        fig = frame(i)
        for _ in range(reps):
            save(fig)
        plt.close(fig)
        if i % 10 == 0:
            print(f"day {i}/{len(dates)} {dates[i]} ext={act[i]:.2f}", flush=True)

    # end card: freeze on minimum
    fig = frame(imin, end=True)
    for _ in range(END_FRAMES):
        save(fig)
    plt.close(fig)

    print(f"\nwrote {counter[0]} frames to {FRAMES}")
    print(f"duration ~{counter[0]/FPS:.1f}s at {FPS} fps")

if __name__ == "__main__":
    main()
