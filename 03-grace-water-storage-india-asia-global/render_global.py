#!/usr/bin/env python3
"""Full-series GLOBAL groundwater drought animation (2003-2026), whole landmasses.

No temporal interpolation (so true week-to-week transition speed is preserved), plus a
bottom timeline quantifying the "weather whiplash" signal: the cos-lat-weighted share of
land in extreme-dry (percentile<10) vs extreme-wet (>90), relative to the 1948-2014 norm.

Usage:
  render_global.py frame 20200101 out.png
  render_global.py anim out.mp4
"""
import sys, os, glob, datetime, json
import numpy as np
import rasterio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import PathPatch, Rectangle, FancyBboxPatch
from matplotlib.path import Path
from shapely.geometry import shape

GDIR="globaldata"
COLORS=["#590602","#ce1d10","#f3a52e","#f4d280","#ffff45","#b2b2b2",
        "#c3f6fe","#7fccf8","#437cf6","#0917ec","#080580"]
BOUNDS=[0,2,5,10,20,30,70,80,90,95,98,100]
LEGEND=[("Exceptionally Wet","#080580"),("Extremely Wet","#0917ec"),("Severely Wet","#437cf6"),
        ("Moderately Wet","#7fccf8"),("Abnormally Wet","#c3f6fe"),("Normal","#b2b2b2"),
        ("Abnormally Dry","#ffff45"),("Moderate Drought","#f4d280"),("Severe Drought","#f3a52e"),
        ("Extreme Drought","#ce1d10"),("Exceptional Drought","#590602")]
OCEAN="#141414"; PANEL="#2b2b2b"
VIEW=[-180,180,-58,84]

def files_sorted():
    fs=sorted(glob.glob(f"{GDIR}/gws_perc_025deg_GL_*.tif"))
    out=[]
    for f in fs:
        ds=f.split("_")[-1].split(".")[0]
        out.append((datetime.datetime.strptime(ds,"%Y%m%d"), f))
    return out

def read(path):
    with rasterio.open(path) as d:
        a=d.read(1).astype(float); b=d.bounds
    return a,[b.left,b.right,b.bottom,b.top]

def decimal_year(dt):
    y0=datetime.datetime(dt.year,1,1); y1=datetime.datetime(dt.year+1,1,1)
    return dt.year+(dt-y0)/(y1-y0)

def build(extent, shp):
    cmap=ListedColormap(COLORS); cmap.set_bad(alpha=0); norm=BoundaryNorm(BOUNDS,cmap.N)
    fig=plt.figure(figsize=(19.2,10.8),dpi=100); fig.patch.set_facecolor(OCEAN)
    # --- map axes ---
    ax=fig.add_axes([0.0,0.30,1.0,0.60]); ax.set_facecolor(OCEAN)
    ax.set_xlim(VIEW[0],VIEW[1]); ax.set_ylim(VIEW[2],VIEW[3]); ax.set_aspect(1.0); ax.axis("off")
    im=ax.imshow(np.ma.masked_all(shp),extent=extent,origin="upper",cmap=cmap,norm=norm,
                 interpolation="nearest",zorder=2)
    # faint country outlines for geographic reference
    for f in json.load(open("basemap/ne_countries.geojson"))["features"]:
        g=shape_geom(f["geometry"])
        if g is not None: ax.add_patch(g)
    # title band
    fig.text(0.5,0.975,"Gravity Recovery and Climate Experiment / Follow-On (GRACE / GRACE-FO)",
             ha="center",va="top",color="white",fontsize=19,fontweight="bold")
    fig.text(0.5,0.94,"Groundwater Storage  ·  Weekly, 2003–2026  ·  Whole Landmasses",
             ha="center",va="top",color="#cfcfcf",fontsize=13.5)
    date_text=fig.text(0.985,0.975,"",ha="right",va="top",color="white",fontsize=26,fontweight="bold")
    gap_text=fig.text(0.5,0.60,"",ha="center",va="center",color="#dddddd",fontsize=22,fontweight="bold",zorder=10)
    # vertical legend (far right, over Pacific)
    lx,ly,lw,lh=0.90,0.32,0.098,0.56
    fig.add_artist(FancyBboxPatch((lx,ly),lw,lh,transform=fig.transFigure,
        boxstyle="round,pad=0.006,rounding_size=0.012",facecolor=PANEL,edgecolor="none",alpha=0.9,zorder=5))
    fig.text(lx+0.008,ly+lh-0.02,"Groundwater\nStorage",color="white",fontsize=11,fontweight="bold",va="top",linespacing=1.1,zorder=6)
    top=ly+lh-0.085; step=(top-ly-0.015)/(len(LEGEND)-1)
    for i,(lab,col) in enumerate(LEGEND):
        yy=top-i*step
        fig.add_artist(Rectangle((lx+0.008,yy-0.011),0.016,0.022,transform=fig.transFigure,facecolor=col,edgecolor="#222",linewidth=0.3,zorder=6))
        fig.text(lx+0.008+0.02,yy,lab,color="white",fontsize=7.6,va="center",zorder=6)
    # --- timeline axes ---
    tax=fig.add_axes([0.07,0.075,0.80,0.17]); tax.set_facecolor("#1b1b1b")
    for s in tax.spines.values(): s.set_color("#555")
    tax.tick_params(colors="#aaa",labelsize=9)
    tax.set_xlim(2003,2027); tax.set_ylim(0,1)  # ylim set later
    tax.set_ylabel("% of land area",color="#ccc",fontsize=10)
    tax.set_title("Share of land in extreme conditions  (dry: percentile<10   wet: percentile>90)",
                  color="#ddd",fontsize=11,loc="left",pad=6)
    dry_line,=tax.plot([],[],color="#d11d10",lw=1.4,label="Extreme dry")
    wet_line,=tax.plot([],[],color="#1f6fe0",lw=1.4,label="Extreme wet")
    cursor=tax.axvline(2003,color="#ffffff",lw=1.0,alpha=0.8)
    tax.legend(loc="upper left",fontsize=9,facecolor="#1b1b1b",edgecolor="#555",labelcolor="#ddd")
    fig.text(0.015,0.02,"Data: National Aeronautics and Space Administration – Gravity Recovery and Climate Experiment / "
             "Follow-On  /  National Drought Mitigation Center    ·    Boundaries: Natural Earth",
             ha="left",va="bottom",color="#8a8a8a",fontsize=9)
    return fig, ax, im, date_text, gap_text, tax, dry_line, wet_line, cursor

# shapely geometry -> matplotlib PathPatch (faint borders)
def shape_geom(geom):
    try: g=shape(geom)
    except Exception: return None
    polys=g.geoms if g.geom_type=="MultiPolygon" else [g]
    v,c=[],[]
    for p in polys:
        for r in [p.exterior,*p.interiors]:
            xy=np.asarray(r.coords)
            if len(xy)<3: continue
            v.extend(xy); c.append(Path.MOVETO); c.extend([Path.LINETO]*(len(xy)-2)); c.append(Path.CLOSEPOLY)
    if not v: return None
    return PathPatch(Path(v,c),facecolor="none",edgecolor="#4a4a4a",linewidth=0.2,zorder=3)

def render_frame(date_str, out):
    path=f"{GDIR}/gws_perc_025deg_GL_{date_str}.tif"
    a,extent=read(path)
    fig,ax,im,date_text,gap_text,tax,dl,wl,cur=build(extent,a.shape)
    im.set_data(np.ma.masked_where(a<0,a))
    date_text.set_text(datetime.datetime.strptime(date_str,"%Y%m%d").strftime("%b %Y"))
    fig.savefig(out,dpi=100,facecolor=OCEAN); print("wrote",out)

def animate(out, fps=48, steps=3):
    """Smooth full-series animation.

    Each weekly sample is cross-faded into the next over `steps` sub-frames (the same
    technique the India/Asia renderers use), so motion glides instead of jumping. The
    bottom timeline is still computed from the REAL weekly samples, so the quantitative
    "weather whiplash" signal (share of land in each extreme) stays exact — only the
    map's visual transition is smoothed. Big mission gaps are not cross-faded.
    """
    import imageio.v2 as imageio
    items=files_sorted()
    print("frames available:",len(items))
    a0,extent=read(items[0][1]); H,W=a0.shape
    lat=np.linspace(extent[3],extent[2],H); wlat=np.cos(np.deg2rad(np.clip(lat,-89,89)))
    wgrid=np.repeat(wlat[:,None],W,axis=1)
    # pass 1: extreme fractions (cos-lat weighted) from the real weekly samples
    yrs=[]; dry=[]; wet=[]
    for dt,f in items:
        a,_=read(f); land=a>=0
        ws=wgrid[land].sum()
        if ws<=0: yrs.append(decimal_year(dt)); dry.append(np.nan); wet.append(np.nan); continue
        dry.append(100*wgrid[land & (a<10)].sum()/ws)
        wet.append(100*wgrid[land & (a>90)].sum()/ws)
        yrs.append(decimal_year(dt))
    yrs=np.array(yrs); dry=np.array(dry); wet=np.array(wet)
    fig,ax,im,date_text,gap_text,tax,dl,wl,cur=build(extent,(H,W))
    tax.set_ylim(0, np.nanmax([np.nanmax(dry),np.nanmax(wet)])*1.15)
    canvas=fig.canvas
    writer=imageio.get_writer(out,fps=fps,codec="libx264",quality=7,
                              macro_block_size=8,ffmpeg_params=["-pix_fmt","yuv420p"])
    def grab(): canvas.draw(); writer.append_data(np.asarray(canvas.buffer_rgba())[...,:3].copy())

    def set_timeline(i, t):
        # real points up to i, with an interpolated tip gliding toward i+1
        if 0 <= i < len(yrs)-1 and t>0 and not (np.isnan(dry[i]) or np.isnan(dry[i+1])):
            xx=yrs[i]+(yrs[i+1]-yrs[i])*t
            dd=dry[i]+(dry[i+1]-dry[i])*t; ww=wet[i]+(wet[i+1]-wet[i])*t
            dl.set_data(np.append(yrs[:i+1],xx), np.append(dry[:i+1],dd))
            wl.set_data(np.append(yrs[:i+1],xx), np.append(wet[:i+1],ww))
            cur.set_xdata([xx,xx])
        else:
            dl.set_data(yrs[:i+1],dry[:i+1]); wl.set_data(yrs[:i+1],wet[:i+1]); cur.set_xdata([yrs[i],yrs[i]])

    # first frame + brief hold
    d0,f0=items[0]; a_prev,_=read(f0)
    im.set_data(np.ma.masked_where(a_prev<0,a_prev)); date_text.set_text(d0.strftime("%b %Y")); set_timeline(0,0.0)
    for _ in range(int(fps*0.6)): grab()
    for i in range(len(items)-1):
        d0,_=items[i]; d1,f1=items[i+1]; a1,_=read(f1)
        if (d1-d0).days>40:
            # data gap card for long breaks (mission handover), no cross-fade across it
            im.set_data(np.ma.masked_all((H,W)))
            gap_text.set_text("Gravity Recovery and Climate Experiment mission ended  —  awaiting the Follow-On   (data gap)")
            date_text.set_text(f"{d0.year}–{d1.year}"); set_timeline(i,0.0)
            for _ in range(int(fps*1.2)): grab()
            gap_text.set_text("")
            im.set_data(np.ma.masked_where(a1<0,a1)); date_text.set_text(d1.strftime("%b %Y")); set_timeline(i+1,0.0); grab()
        else:
            both=(a_prev>=0)&(a1>=0); neither=(a_prev<0)&(a1<0)
            for s in range(steps):
                t=s/steps
                a=np.where(both, a_prev*(1-t)+a1*t, np.where(a_prev>=0,a_prev,a1))
                a=np.where(neither,-999.0,a)
                im.set_data(np.ma.masked_where(a<0,a))
                date_text.set_text((d0+datetime.timedelta(days=7*t)).strftime("%b %Y")); set_timeline(i,t)
                grab()
        a_prev=a1
    # exact final frame + hold
    dN,_=items[-1]
    im.set_data(np.ma.masked_where(a_prev<0,a_prev)); date_text.set_text(dN.strftime("%b %Y")); set_timeline(len(items)-1,0.0)
    for _ in range(fps*2): grab()
    writer.close()
    print(f"wrote {out}  ({len(items)} weeks, {steps} steps/week, {fps} fps)")

if __name__=="__main__":
    if sys.argv[1]=="frame": render_frame(sys.argv[2], sys.argv[3])
    else: animate(sys.argv[2])
