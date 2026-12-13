#!/usr/bin/env python3
"""Render GRACE-FO India drought-indicator frames / animation, styled after NASA SVS #5574.
Uses Survey of India boundaries for the national + state outlines.

Usage:
  render_india.py frame gws 20261102 out.png      # single frame
  render_india.py anim  gws out.mp4               # interpolated weekly animation
"""
import sys, os, datetime
import numpy as np
import rasterio
from rasterio.windows import from_bounds
import geopandas as gpd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import PathPatch, Rectangle, FancyBboxPatch
from matplotlib.path import Path
from shapely.ops import unary_union

GLOBAL = "globaldata"
SOI = "/Users/priyankashukla/Documents/miscellaneous/India/91/STATE_BOUNDARY.shp"

# palette sampled from the NASA gws.mp4 legend (low percentile -> high)
COLORS = ["#590602","#ce1d10","#f3a52e","#f4d280","#ffff45","#b2b2b2",
          "#c3f6fe","#7fccf8","#437cf6","#0917ec","#080580"]
BOUNDS = [0,2,5,10,20,30,70,80,90,95,98,100]
LEGEND = [("Exceptionally Wet","#080580"),("Extremely Wet","#0917ec"),("Severely Wet","#437cf6"),
          ("Moderately Wet","#7fccf8"),("Abnormally Wet","#c3f6fe"),("Normal","#b2b2b2"),
          ("Abnormally Dry","#ffff45"),("Moderate Drought","#f4d280"),("Severe Drought","#f3a52e"),
          ("Extreme Drought","#ce1d10"),("Exceptional Drought","#590602")]
VAR_TITLE = {"gws":"Groundwater Storage","rtzsm":"Root Zone Soil Moisture","sfsm":"Surface Soil Moisture"}
OCEAN="#202020"; LAND="#434343"; PANEL="#565656"
GRID="#8c8c8c"; GRIDLW=0.25   # light grey lines separating data cells (as in NASA's video)
VIEW = [62.5, 101.5, 4.0, 40.8]   # lon/lat view window (headroom for centered title)
IN_BBOX = [66.0, 99.0, 5.0, 38.0] # raster crop window

def geom_path(geom):
    polys = geom.geoms if geom.geom_type=="MultiPolygon" else [geom]
    v,c=[],[]
    for p in polys:
        for r in [p.exterior,*p.interiors]:
            xy=np.asarray(r.coords);
            if len(xy)<3: continue
            v.extend(xy); c.append(Path.MOVETO); c.extend([Path.LINETO]*(len(xy)-2)); c.append(Path.CLOSEPOLY)
    return Path(v,c)

def load_boundaries():
    states = gpd.read_file(SOI).to_crs(4326)
    country = unary_union(states.geometry.values)
    return states, country

def read_window(var, date_str):
    tif = f"{GLOBAL}/{var}_perc_025deg_GL_{date_str}.tif"
    with rasterio.open(tif) as ds:
        w = from_bounds(IN_BBOX[0],IN_BBOX[2],IN_BBOX[1],IN_BBOX[3],ds.transform)
        a = ds.read(1, window=w).astype(float)
        wb = rasterio.windows.bounds(w, ds.transform)
    return a, [wb[0],wb[2],wb[1],wb[3]]

def build_fig(var, states, country, extent, shape):
    import json
    cmap=ListedColormap(COLORS); cmap.set_bad(alpha=0); norm=BoundaryNorm(BOUNDS,cmap.N)
    fig=plt.figure(figsize=(19.2,10.8),dpi=100); fig.patch.set_facecolor(OCEAN)
    ax=fig.add_axes([0,0,1,1]); ax.set_facecolor(OCEAN)
    ax.set_xlim(VIEW[0],VIEW[1]); ax.set_ylim(VIEW[2],VIEW[3])
    ax.set_aspect(1/np.cos(np.deg2rad(21))); ax.axis("off")
    # (no neighbour land fill: everything outside India stays dark)
    # data layer (clipped to India)
    cpath=geom_path(country)
    clip=PathPatch(cpath,transform=ax.transData,facecolor="none",edgecolor="none"); ax.add_patch(clip)
    H,W=shape
    xe=np.linspace(extent[0],extent[1],W+1); ye=np.linspace(extent[3],extent[2],H+1)
    X,Y=np.meshgrid(xe,ye)
    im=ax.pcolormesh(X,Y,np.ma.masked_all((H,W)),cmap=cmap,norm=norm,
                     edgecolors=GRID,linewidth=GRIDLW,antialiased=True,zorder=2)
    im.set_clip_path(clip)
    # state + national boundaries (Survey of India)
    states.boundary.plot(ax=ax,color="black",linewidth=0.7,zorder=3)
    ax.add_patch(PathPatch(cpath,transform=ax.transData,facecolor="none",edgecolor="black",linewidth=1.6,zorder=4))
    # centered title (full names, no abbreviations)
    ax.text(0.5,0.975,"Gravity Recovery and Climate Experiment Follow-On (GRACE-FO)",
            transform=ax.transAxes,ha="center",va="top",color="white",fontsize=18,fontweight="bold",zorder=6)
    ax.text(0.5,0.935,f"{VAR_TITLE[var]}  ·  Monitoring Drought in India",
            transform=ax.transAxes,ha="center",va="top",color="#cfcfcf",fontsize=13.5,zorder=6)
    # date, top-right, below the title block so it does not crowd the subtitle
    date_text=ax.text(0.985,0.895,"",transform=ax.transAxes,ha="right",va="top",
                      color="white",fontsize=21,fontweight="bold",zorder=6)
    # source credit, bottom-left (full names), kept clear of the legend
    ax.text(0.015,0.025,"Data: National Aeronautics and Space Administration – Gravity Recovery and Climate\n"
            "Experiment Follow-On (GRACE-FO) / National Drought Mitigation Center\n"
            "Boundaries: Survey of India",
            transform=ax.transAxes,ha="left",va="bottom",color="#9a9a9a",fontsize=10,linespacing=1.3,zorder=6)
    # legend (compact, lowered so it clears the north-east states; title on two lines)
    import textwrap
    lx,ly,lw,lh=0.805,0.015,0.185,0.49
    ax.add_patch(FancyBboxPatch((lx,ly),lw,lh,transform=ax.transAxes,
        boxstyle="round,pad=0.008,rounding_size=0.015",facecolor=PANEL,edgecolor="none",alpha=0.92,zorder=5))
    ax.text(lx+0.012,ly+lh-0.03,textwrap.fill(VAR_TITLE[var],14),transform=ax.transAxes,
            color="white",fontsize=13.5,fontweight="bold",va="top",linespacing=1.1,zorder=6)
    top=ly+lh-0.135; step=(top-ly-0.02)/(len(LEGEND)-1); sw,sh=0.028,step*0.6
    for i,(lab,col) in enumerate(LEGEND):
        yy=top-i*step
        ax.add_patch(Rectangle((lx+0.012,yy-sh/2),sw,sh,transform=ax.transAxes,facecolor=col,edgecolor="#333",linewidth=0.4,zorder=6))
        ax.text(lx+0.012+sw+0.008,yy,lab,transform=ax.transAxes,color="white",fontsize=9.8,va="center",zorder=6)
    return fig, ax, im, date_text

def weekly_dates():
    latest=datetime.date(2026,11,2)
    return [latest-datetime.timedelta(weeks=w) for w in range(52,-1,-1)]  # oldest -> newest

def render_frame(var, date_str, out):
    states, country = load_boundaries()
    a, extent = read_window(var, date_str)
    fig, ax, im, date_text = build_fig(var, states, country, extent, a.shape)
    im.set_array(np.ma.masked_where(a<0,a).ravel())
    d=datetime.datetime.strptime(date_str,"%Y%m%d")
    date_text.set_text(d.strftime("%-d %b %Y"))
    fig.savefig(out,dpi=100,facecolor=OCEAN); print("wrote",out)

def animate(var, out, steps=8, fps=24):
    import imageio.v2 as imageio
    states, country = load_boundaries()
    dates=weekly_dates()
    arrs=[];
    for d in dates:
        a,extent=read_window(var,d.strftime("%Y%m%d")); arrs.append(a)
    fig, ax, im, date_text = build_fig(var, states, country, extent, arrs[0].shape)
    canvas=fig.canvas
    writer=imageio.get_writer(out,fps=fps,codec="libx264",quality=8,
                              macro_block_size=8,ffmpeg_params=["-pix_fmt","yuv420p"])
    def push(a, d):
        im.set_array(np.ma.masked_where(a<0,a).ravel()); date_text.set_text(d.strftime("%-d %b %Y"))
        canvas.draw(); buf=np.asarray(canvas.buffer_rgba()); writer.append_data(buf[...,:3].copy())
    nf=0
    for i in range(len(arrs)-1):
        a0,a1=arrs[i],arrs[i+1]; d0=dates[i]
        both=(a0>=0)&(a1>=0)
        for s in range(steps):
            t=s/steps
            a=np.where(both, a0*(1-t)+a1*t, np.where(a0>=0,a0,a1))
            a=np.where((a0<0)&(a1<0), -999.0, a)
            push(a, d0+datetime.timedelta(days=7*t)); nf+=1
    for _ in range(fps):  # hold last frame ~1s
        push(arrs[-1], dates[-1]); nf+=1
    writer.close(); print(f"wrote {out}  ({nf} frames, {fps} fps, ~{nf/fps:.1f}s)")

if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="frame":
        render_frame(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        animate(sys.argv[2], sys.argv[3])
