#!/usr/bin/env python3
"""Publication / LinkedIn figures from the REAL NISAR GUNW (2026 Azuero-Sona Mw 7.7).
Renders styled wrapped + unwrapped LOS maps (graticule, N arrow, scale bar, beachball).

Data source: data/coseismic_hybrid_field.npz produced by nearfault_offset_rebuild.py -
i.e. the IONOSPHERE-corrected LOS field with the near-fault rebuilt from NISAR pixel
OFFSETS (the unwrapping-free near-fault truth) merged with the bridged phase in the
far/intermediate field, masked and referenced to R. Run fix_unwrapping.py then
nearfault_offset_rebuild.py first.
"""
import os, numpy as np
from pyproj import Transformer
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Wedge, FancyArrowPatch
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "figures") + os.sep
NPZ = os.path.join(ROOT, "data", "coseismic_hybrid_field.npz")
EPI_LON, EPI_LAT = -80.769, 7.587
HALF_KM = 55.0
WL = 0.2439                      # L-band wavelength (m) from the product
FRINGE = WL/2*100               # cm of LOS per 2-pi cycle = 12.19 cm
INK="#15202b"; MUT="#5c6773"; ACC="#d6342a"

STOPS=[(0,0,235,255),(0.14,40,110,250),(0.26,120,70,240),(0.38,225,45,215),(0.5,255,55,95),
       (0.6,255,95,45),(0.72,255,195,0),(0.83,205,250,0),(0.92,40,225,110),(1,0,235,255)]
CMAP=LinearSegmentedColormap.from_list("gsi",[(p,(r/255,g/255,b/255)) for p,r,g,b in STOPS],N=512)

# ---- load the iono-corrected, unwrapping-fixed field (already cropped + referenced) ----
if not os.path.exists(NPZ):
    raise SystemExit("missing %s - run nearfault_offset_rebuild.py first" % NPZ)
d = np.load(NPZ)
X = d["x"].astype("float64"); Y = d["y"].astype("float64")
los = d["los_hybrid"].astype("float32")      # hybrid (offsets near-fault + phase far-field), iono-corrected, ref R
step = float(d["across_fault_step_cm"])
# the hybrid field uses los = +phase*... (toward-sat +); flip sign to preserve the
# original "blue = toward satellite, red = away" display convention.
los = -los
print("loaded hybrid field", los.shape, "| across-fault step %.0f cm" % step)

# approx geographic extent (small area -> UTM axes ~ lon/lat)
inv=Transformer.from_crs(32617,4326,always_xy=True)
lon_l,_=inv.transform(X.min(),Y.mean()); lon_r,_=inv.transform(X.max(),Y.mean())
_,lat_b=inv.transform(X.mean(),Y.min()); _,lat_t=inv.transform(X.mean(),Y.max())
ext=[lon_l,lon_r,lat_b,lat_t]
kmLon=111.0*np.cos(np.radians(EPI_LAT))

def furniture(ax, title, sub):
    halo=[pe.withStroke(linewidth=2.4,foreground="white")]
    for x in np.arange(-81.4,-80.0,0.3): ax.axvline(x,color="k",lw=0.5,alpha=0.18,zorder=3)
    for y in np.arange(7.0,8.4,0.3):   ax.axhline(y,color="k",lw=0.5,alpha=0.18,zorder=3)
    ax.tick_params(labelsize=10,color="#555")
    ax.set_xlabel("Longitude",fontsize=11); ax.set_ylabel("Latitude",fontsize=11)
    # epicenter
    ax.plot([EPI_LON],[EPI_LAT],marker="*",ms=20,mfc="#ffd400",mec="#111",mew=1.3,zorder=9)
    ax.text(EPI_LON+0.012,EPI_LAT+0.012,"epicenter\n7.587°N, 80.769°W",fontsize=9,
            weight="bold",color="#111",zorder=9,path_effects=halo)
    # N arrow (bottom-left white area, clear of the boxes)
    ax.annotate("",xy=(0.075,0.33),xytext=(0.075,0.22),xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>",color=INK,lw=2.2),zorder=10)
    ax.text(0.075,0.345,"N",transform=ax.transAxes,ha="center",fontsize=13,weight="bold",
            color=INK,zorder=10,path_effects=halo)
    # scale bar 20 km
    bard=20.0/kmLon; x0=ext[1]-0.07-bard; yb=ext[2]+0.045
    ax.plot([x0,x0+bard],[yb,yb],color="k",lw=2.4,zorder=10,solid_capstyle="butt",
            path_effects=[pe.withStroke(linewidth=4.5,foreground="white")])
    for xx_ in (x0,x0+bard/2,x0+bard):
        ax.plot([xx_,xx_],[yb-0.012,yb+0.012],color="k",lw=2.4,zorder=10,
                path_effects=[pe.withStroke(linewidth=4.5,foreground="white")])
    ax.text(x0+bard/2,yb+0.02,"0        10        20 km",ha="center",fontsize=9,weight="bold",
            color="#111",zorder=10,path_effects=halo)
    # dates / dataset box
    ax.text(0.015,0.985,"NISAR (NASA–ISRO Synthetic Aperture Radar)\nLevel-2 Geocoded Unwrapped Interferogram\n"
            "L-band · horizontal (HH) polarization\n1st observation: 2026/09/27\n2nd observation: 2026/10/09\n"
            "descending pass · path 141, frame 85",
            transform=ax.transAxes,va="top",ha="left",fontsize=8.8,family="monospace",zorder=10,
            bbox=dict(boxstyle="round,pad=0.4",fc="white",ec="#cfcfca",alpha=0.9))
    ax.text(0.985,0.985,"2026/10/09\nMw 7.7",transform=ax.transAxes,va="top",ha="right",
            fontsize=13,weight="bold",family="monospace",zorder=10,
            bbox=dict(boxstyle="round,pad=0.4",fc="white",ec="#cfcfca",alpha=0.9))
    ax.set_title(title,fontsize=15,weight="bold",color=INK,pad=26)
    ax.text(0.5,1.012,sub,transform=ax.transAxes,ha="center",fontsize=10.5,color=MUT,family="monospace")

def beachball(fig, rect):
    bb=fig.add_axes(rect); bb.set_aspect("equal"); bb.axis("off"); bb.set_xlim(-1.2,1.2); bb.set_ylim(-1.2,1.2)
    bb.add_patch(Circle((0,0),1,fc="white",ec="k",lw=1.4,zorder=1))
    from matplotlib.patches import Wedge as W
    import matplotlib.patches as mp
    cp=mp.Circle((0,0),1,transform=bb.transData)
    for ang in (0,180):
        w=W((0,0),1,ang+25+45,ang+25+135,fc="k",ec="none",zorder=2); w.set_clip_path(cp); bb.add_patch(w)
    bb.add_patch(Circle((0,0),1,fc="none",ec="k",lw=1.4,zorder=3))

CREDIT=("Data: NISAR (NASA–ISRO SAR) · Level-2 Geocoded Unwrapped Interferogram · Alaska Satellite Facility "
        "· line-of-sight displacement from unwrapped interferometric SAR phase")

# ---------- figure 1: wrapped ----------
fig,ax=plt.subplots(figsize=(11,10),dpi=160); fig.patch.set_facecolor("white")
ax.imshow(np.mod(los,FRINGE)/FRINGE,extent=ext,origin="upper",cmap=CMAP,aspect=(1/np.cos(np.radians(EPI_LAT))),
          interpolation="nearest",zorder=2)
furniture(ax,"Azuero–Soná, Panama — coseismic interferogram",
          "wrapped line-of-sight phase  ·  one color cycle = %.1f cm (half-wavelength, L-band)"%FRINGE)
beachball(fig,[0.70,0.70,0.12,0.12])
cax=ax.inset_axes([0.28,0.055,0.44,0.03])   # anchored to the map, over the white lower area
cax.imshow(np.linspace(0,1,512)[None,:],aspect="auto",cmap=CMAP,extent=[0,FRINGE,0,1]); cax.set_yticks([])
cax.set_xticks([0,FRINGE/2,FRINGE]); cax.set_xticklabels(["0","%.1f"%(FRINGE/2),"%.1f cm"%FRINGE],fontsize=9)
cax.tick_params(length=3,pad=2)
cax.set_xlabel("Line-of-sight displacement per color cycle  (one fringe = half-wavelength)",fontsize=9.3,labelpad=2)
for s in cax.spines.values(): s.set_edgecolor("#333"); s.set_linewidth(0.6)
fig.text(0.5,0.045,CREDIT,ha="center",fontsize=8.5,color="#9aa3ad",family="monospace")
fig.savefig(OUT+"panama_REAL_wrapped_pub.png",dpi=160,facecolor="white",bbox_inches="tight")
plt.close(fig); print("saved panama_REAL_wrapped_pub.png")

# ---------- figure 2: unwrapped LOS ----------
vmax=float(np.nanpercentile(np.abs(los),97))
fig,ax=plt.subplots(figsize=(11,10),dpi=160); fig.patch.set_facecolor("white")
im=ax.imshow(los,extent=ext,origin="upper",cmap="RdBu_r",vmin=-vmax,vmax=vmax,
             aspect=(1/np.cos(np.radians(EPI_LAT))),interpolation="nearest",zorder=2)
furniture(ax,"Azuero–Soná, Panama — line-of-sight displacement",
          "ionosphere-corrected · near-fault from NISAR pixel offsets + far-field phase · referenced to point R · blue = toward satellite, red = away · left-lateral strike-slip")
cb=fig.colorbar(im,ax=ax,shrink=0.62,pad=0.02); cb.set_label("Line-of-sight displacement (cm)",fontsize=11)
cb.ax.tick_params(labelsize=10)
fig.text(0.5,0.045,CREDIT,ha="center",fontsize=8.5,color="#9aa3ad",family="monospace")
fig.savefig(OUT+"panama_REAL_los_pub.png",dpi=160,facecolor="white",bbox_inches="tight")
plt.close(fig); print("saved panama_REAL_los_pub.png")
print("DONE")
