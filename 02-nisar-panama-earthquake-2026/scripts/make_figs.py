#!/usr/bin/env python3
"""Render LinkedIn-ready figures for the 2026 Mw 7.7 Azuero-Sona (Panama) earthquake:
   (1) NISAR-style wrapped interferogram, (2) half-globe locator, (3) LOS time-series.
   The deformation is a forward model (single left-lateral screw dislocation); the
   dataset/bands/dates/location are the real reported values."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Polygon, FancyArrowPatch, Wedge, Rectangle
from matplotlib.collections import PatchCollection
from scipy.ndimage import gaussian_filter

OUT = "/Users/priyankashukla/Documents/miscellaneous/"

# ---- GSI-style cyclic colormap ----
STOPS = [(0.00,0,235,255),(0.14,40,110,250),(0.26,120,70,240),(0.38,225,45,215),
         (0.50,255,55,95),(0.60,255,95,45),(0.72,255,195,0),(0.83,205,250,0),
         (0.92,40,225,110),(1.00,0,235,255)]
CMAP = LinearSegmentedColormap.from_list(
    "gsi_cyclic", [(p, (r/255,g/255,b/255)) for p,r,g,b in STOPS], N=512)

INK="#15202b"; MUT="#5c6773"; ACC="#d6342a"

# ---------------------------------------------------------------- interferogram
def render_interferogram():
    W,H = 1600,1120
    lonMin,lonMax,latMin,latMax = -81.55,-80.00,7.05,8.15
    lon0,lat0 = -80.769,7.587
    kmLon,kmLat = 110.0,111.0
    Lf = 0.12                      # m per color cycle (~12 cm)
    e = np.array([0.61,0.12,0.78]) # ascending L-band LOS (E,N,U)
    az = np.radians(115.0); de,dn = np.sin(az),np.cos(az)
    a,D,slip,wt = 44.0,12.0,5.5,14.0
    R,Q = 48.0,1.3
    k = e[0]*de + e[1]*dn

    lon = np.linspace(lonMin,lonMax,W)
    lat = np.linspace(latMax,latMin,H)
    LON,LAT = np.meshgrid(lon,lat)
    eKm = (LON-lon0)*kmLon; nKm = (LAT-lat0)*kmLat
    xi = eKm*de + nKm*dn; eta = eKm*(-dn) + nKm*de
    taper = 0.5*(np.tanh((a-xi)/wt)+np.tanh((a+xi)/wt))
    upar = (slip/np.pi)*np.arctan(eta/D)*taper
    lobe = Q*(xi/(xi*xi+eta*eta+D*D))*np.exp(-(xi*xi+eta*eta)/(2*R*R))*eta
    los = (upar+lobe)*k
    grad = np.abs(k*(slip/np.pi)*taper*(D/(eta*eta+D*D)))/Lf*((lonMax-lonMin)*kmLon/W)

    rng = np.random.default_rng(20261009)
    coh = gaussian_filter(rng.random((H,W)), sigma=20); coh=(coh-coh.min())/(np.ptp(coh))
    phase_noise = (rng.random((H,W))-0.5)*0.28*(1-coh)
    t = np.mod(los/Lf + phase_noise, 1.0)
    rgb = CMAP(t)[...,:3]

    # decorrelation only where fringes are unresolvably tight (right at the fault)
    incoh = grad>0.95
    rnd = rng.random((H,W))
    rgb_incoh = CMAP(rnd)[...,:3]*(0.82+0.16*rng.random((H,W)))[...,None]
    rgb = np.where(incoh[...,None], rgb_incoh, rgb*(0.965+0.035*rng.random((H,W)))[...,None])
    # no-data corner (top-right), as in real footprints
    yy,xx = np.mgrid[0:H,0:W]
    corner = (xx> W-0.27*W) & (yy < 0.21*H) & ((xx-(W-0.27*W))/(0.27*W) > (0.21*H-yy)/(0.21*H))
    rgb[corner] = np.array([0.968,0.968,0.957])
    rgb = np.clip(rgb,0,1)

    fig = plt.figure(figsize=(13.3,9.6), dpi=150)
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([0.055,0.085,0.90,0.845])
    ax.imshow(rgb, extent=[lonMin,lonMax,latMin,latMax], origin="upper",
              aspect=(kmLat/kmLon), interpolation="bilinear")
    ax.set_xlim(lonMin,lonMax); ax.set_ylim(latMin,latMax)

    # graticule
    xt = [-81.4,-81.0,-80.6,-80.2]; yt=[7.2,7.6,8.0]
    for x in xt: ax.axvline(x,color="k",lw=0.6,alpha=0.28)
    for y in yt: ax.axhline(y,color="k",lw=0.6,alpha=0.28)
    def dm_lon(v):
        d=int(abs(v)); m=int(round((abs(v)-d)*60)); return f"{d}°{m:02d}′W"
    def dm_lat(v):
        d=int(v); m=int(round((v-d)*60)); return f"{d}°{m:02d}′N"
    ax.set_xticks(xt); ax.set_xticklabels([dm_lon(x) for x in xt],fontsize=11,color="#111")
    ax.set_yticks(yt); ax.set_yticklabels([dm_lat(y) for y in yt],fontsize=11,color="#111")
    for s in ax.spines.values(): s.set_edgecolor("#333"); s.set_linewidth(0.8)
    ax.tick_params(length=4,color="#333")

    tb = dict(boxstyle="round,pad=0.4",fc="white",ec="#cfcfca",alpha=0.85)
    ax.text(0.012,0.975,"1st obs.:  2026/09/27\n2nd obs.: 2026/10/09",transform=ax.transAxes,
            va="top",ha="left",fontsize=12.5,family="monospace",bbox=tb,zorder=6)
    ax.text(0.986,0.975,"2026/10/09\nMw 7.7",transform=ax.transAxes,va="top",ha="right",
            fontsize=14,weight="bold",family="monospace",bbox=tb,zorder=6)

    # epicenter + connector
    ax.plot([lon0],[lat0],marker="*",ms=20,mfc="#e21b12",mec="#7a0d08",mew=1.0,zorder=7)
    ax.annotate("",xy=(lon0,lat0),xytext=(-80.50,7.90),
                arrowprops=dict(arrowstyle="-",color="k",lw=1),zorder=5)

    # beachball inset (strike-slip, rotated to WNW-ESE)
    bb = fig.add_axes([0.60,0.70,0.135,0.135]); bb.set_aspect("equal"); bb.axis("off")
    bb.set_xlim(-1.2,1.2); bb.set_ylim(-1.2,1.2)
    bb.add_patch(Circle((0,0),1.0,fc="white",ec="k",lw=1.4,zorder=1))
    rot=25
    for ang in (0,180):
        bb.add_patch(Wedge((0,0),1.0,ang+rot+45,ang+rot+135,fc="k",ec="none",zorder=2))
    bb.add_patch(Circle((0,0),1.0,fc="none",ec="k",lw=1.4,zorder=3))

    def panel(axp):
        axp.set_xticks([]); axp.set_yticks([]); axp.set_facecolor("white")
        for s in axp.spines.values(): s.set_edgecolor("#cfcfca"); s.set_linewidth(1)
        axp.patch.set_alpha(0.9)

    # flight / beam arrows (white panel, well inside the frame)
    fb = fig.add_axes([0.085,0.12,0.10,0.15]); panel(fb); fb.set_xlim(0,1); fb.set_ylim(0,1)
    fb.add_patch(FancyArrowPatch((0.30,0.10),(0.30,0.82),arrowstyle="-|>",mutation_scale=12,color="k",lw=1.6))
    fb.add_patch(FancyArrowPatch((0.30,0.10),(0.92,0.32),arrowstyle="-|>",mutation_scale=12,color="k",lw=1.6))
    fb.text(0.13,0.52,"Flight Dir.",rotation=90,fontsize=9.5,va="center")
    fb.text(0.52,0.07,"Beam Dir.",fontsize=9.5,ha="center")

    # scale bar (20 km, white panel, well inside the frame)
    sb = fig.add_axes([0.76,0.12,0.17,0.058]); panel(sb); sb.set_xlim(0,1); sb.set_ylim(0,1)
    sb.plot([0.12,0.88],[0.40,0.40],color="k",lw=2)
    for xx_ in (0.12,0.5,0.88): sb.plot([xx_,xx_],[0.30,0.50],color="k",lw=2)
    sb.text(0.12,0.62,"0",ha="center",fontsize=9.5); sb.text(0.5,0.62,"10",ha="center",fontsize=9.5)
    sb.text(0.88,0.62,"20 km",ha="center",fontsize=9.5)

    # colorbar (cyclic) with white panel, well inside the frame
    cg = fig.add_axes([0.335,0.12,0.33,0.12]); panel(cg)
    cg.text(0.03,0.85,"◀ Close to satellite",fontsize=9.5,ha="left")
    cg.text(0.97,0.85,"Away from satellite ▶",fontsize=9.5,ha="right")
    cg.text(0.5,0.12,"Displacement between satellite and ground [cm]",fontsize=9.5,ha="center")
    cb = fig.add_axes([0.36,0.165,0.28,0.028])
    cb.imshow(np.linspace(0,1,512)[None,:],aspect="auto",cmap=CMAP,extent=[-12,12,0,1]); cb.set_yticks([])
    cb.set_xticks([-12,0,12]); cb.tick_params(labelsize=9.5,length=3,color="#333",pad=2)
    for s in cb.spines.values(): s.set_edgecolor("#333"); s.set_linewidth(0.6)

    # titles
    fig.text(0.055,0.965,"Azuero–Soná, Panama — coseismic line-of-sight deformation",
             fontsize=18,weight="bold",family="sans-serif",color=INK)
    fig.text(0.055,0.945,"NISAR L-band interferogram  ·  Mw 7.7, 9 Oct 2026  ·  1 color cycle ≈ 12 cm LOS",
             fontsize=11.5,color=MUT,family="monospace")
    fig.text(0.055,0.018,"Modeled coseismic deformation · NISAR L-band pair 27 Sep – 09 Oct 2026 (ref. LiCSAR) "
             "· epicenter 7.587°N, 80.769°W · schematic for science communication",
             fontsize=8.5,color="#9aa3ad",family="monospace")
    fig.savefig(OUT+"panama_interferogram.png",dpi=150,facecolor="white")
    plt.close(fig)
    print("saved panama_interferogram.png")

# ---------------------------------------------------------------- half globe
NA=[(-165,60),(-168,65),(-156,71),(-128,70),(-100,69),(-82,70),(-61,60),(-55,52),
    (-66,47),(-70,42),(-74,39),(-76,35),(-81,30),(-80,26),(-83,28),(-90,29),(-94,29),
    (-97,26),(-97,20),(-105,20),(-106,23),(-110,24),(-114,28),(-117,33),(-121,35),
    (-124,40),(-124,46),(-128,51),(-133,56),(-140,59),(-150,59),(-160,58),(-165,60)]
CA=[(-97,20),(-92,16),(-88,16),(-84,11),(-80,9),(-77,8),(-79,8.5),(-83,10),(-87,13),
    (-91,15),(-95,17),(-97,20)]
SA=[(-77,8),(-72,11),(-62,10),(-50,0),(-35,-5),(-34,-8),(-38,-13),(-39,-18),(-48,-25),
    (-48,-30),(-57,-35),(-62,-40),(-65,-45),(-68,-50),(-74,-52),(-71,-45),(-73,-37),
    (-71,-30),(-71,-20),(-76,-14),(-81,-6),(-80,-2),(-78,2),(-77,8)]
GR=[(-45,60),(-30,60),(-20,70),(-25,78),(-40,80),(-55,78),(-60,70),(-50,62),(-45,60)]
AF=[(-17,21),(-16,14),(-8,5),(0,5),(8,4),(9,-1),(13,-6),(12,-16),(15,-28),(18,-34),
    (25,-34),(20,-28),(16,-20),(13,-10),(9,0),(5,8),(-5,10),(-12,15),(-17,21)]
EU=[(-10,37),(-2,36),(3,43),(0,48),(-9,48),(-10,43),(-10,37)]
LANDS=[NA,CA,SA,GR,AF,EU]

def ortho(lon,lat,lon0,lat0):
    lon,lat,lon0,lat0 = map(np.radians,[np.asarray(lon,float),np.asarray(lat,float),lon0,lat0])
    cosc = np.sin(lat0)*np.sin(lat)+np.cos(lat0)*np.cos(lat)*np.cos(lon-lon0)
    x = np.cos(lat)*np.sin(lon-lon0)
    y = np.cos(lat0)*np.sin(lat)-np.sin(lat0)*np.cos(lat)*np.cos(lon-lon0)
    return x,y,cosc

def render_globe():
    lon0,lat0 = -75.0,12.0
    fig = plt.figure(figsize=(8,8),dpi=150); fig.patch.set_facecolor("white")
    ax = fig.add_axes([0.02,0.02,0.96,0.96]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.18,1.18); ax.set_ylim(-1.18,1.18)

    ocean="#5bb4e8"; land="#f5ecd6"; grat="#ffffff"
    globe = Circle((0,0),1.0,fc=ocean,ec="none",zorder=1)
    ax.add_patch(globe)
    # graticule
    for mer in range(-180,181,30):
        la=np.linspace(-90,90,120); x,y,c=ortho([mer]*120,la,lon0,lat0)
        x=np.where(c>=0,x,np.nan); y=np.where(c>=0,y,np.nan)
        ax.plot(x,y,color=grat,lw=0.5,alpha=0.22,zorder=2)
    for par in range(-60,61,30):
        lo=np.linspace(-180,180,240); x,y,c=ortho(lo,[par]*240,lon0,lat0)
        x=np.where(c>=0,x,np.nan); y=np.where(c>=0,y,np.nan)
        ax.plot(x,y,color=grat,lw=0.5,alpha=0.22,zorder=2)
    # land
    for poly in LANDS:
        lo=[p[0] for p in poly]; la=[p[1] for p in poly]
        x,y,c=ortho(lo,la,lon0,lat0)
        r=np.hypot(x,y); back=c<0
        x=np.where(back,x/np.where(r==0,1,r),x); y=np.where(back,y/np.where(r==0,1,r),y)
        pg=Polygon(np.column_stack([x,y]),closed=True,fc=land,ec="#cda96a",lw=0.6,zorder=3)
        pg.set_clip_path(globe); ax.add_patch(pg)
    # deep-blue vignette at the limb for a 3D sphere feel
    grad=np.zeros((400,400,4)); yy,xx=np.mgrid[0:400,0:400]
    rr=np.hypot(xx-200,yy-200)/200.0
    grad[...,0]=0.05; grad[...,1]=0.28; grad[...,2]=0.52
    grad[...,3]=np.clip((rr-0.5)/0.5,0,1)*0.55
    im=ax.imshow(grad,extent=[-1,1,-1,1],zorder=4,interpolation="bilinear"); im.set_clip_path(globe)
    # soft glossy highlight (upper-left)
    gx=np.linspace(-1,1,400); GX,GY=np.meshgrid(gx,gx)
    hl=np.zeros((400,400,4)); hl[...,0:3]=1.0
    hl[...,3]=np.clip(0.44-np.hypot(GX+0.34,GY-0.34),0,0.44)*0.85
    imh=ax.imshow(hl,extent=[-1,1,-1,1],origin="lower",zorder=4.6,interpolation="bilinear"); imh.set_clip_path(globe)
    ax.add_patch(Circle((0,0),1.0,fc="none",ec="#2a7fb8",lw=3,zorder=5))

    # Panama marker
    px,py,pc=ortho([-80.769],[7.587],lon0,lat0)
    px,py=float(px[0]),float(py[0])
    ax.plot([px],[py],marker="o",ms=10,mfc=ACC,mec="white",mew=1.6,zorder=7)
    ax.add_patch(Circle((px,py),0.055,fc="none",ec=ACC,lw=1.4,alpha=0.8,zorder=6))
    # callout
    lx,ly=px+0.42,py+0.40
    ax.annotate("",xy=(px,py),xytext=(lx,ly),arrowprops=dict(arrowstyle="-",color=INK,lw=1.1),zorder=7)
    ax.text(lx+0.01,ly+0.02,"Mw 7.7 Azuero–Soná\nPanama · 7.59°N, 80.77°W",
            fontsize=12,weight="bold",color=INK,va="bottom",
            bbox=dict(boxstyle="round,pad=0.3",fc="white",ec="#d8dde3"),zorder=8)

    fig.text(0.5,0.965,"Location on Earth — Isthmus of Panama, Central America",
             ha="center",fontsize=14,weight="bold",color=INK)
    fig.savefig(OUT+"panama_global_locator.png",dpi=150,facecolor="white")
    plt.close(fig); print("saved panama_global_locator.png")

# ---------------------------------------------------------------- publication globe
PLACES = [  # (lon, lat, text, kind)
    (-104, 42, "NORTH\nAMERICA", "land"),
    (-59, -12, "SOUTH\nAMERICA", "land"),
    (-18, 20, "AFRICA", "land"),
    (-128, -12, "PACIFIC\nOCEAN", "sea"),
    (-33, 24, "ATLANTIC\nOCEAN", "sea"),
    (-73, 16, "Caribbean Sea", "sea"),
]

def render_globe_pub():
    lon0, lat0 = -75.0, 12.0
    fig = plt.figure(figsize=(9.6,11.0), dpi=200); fig.patch.set_facecolor("white")
    fig.text(0.5,0.968,"Mw 7.7 Azuero–Soná Earthquake — Location",ha="center",
             fontsize=21,weight="bold",color=INK)
    fig.text(0.5,0.941,"Isthmus of Panama, Central America  ·  9 October 2026  ·  "
             "orthographic projection centred 12°N, 75°W",ha="center",fontsize=11.5,color=MUT)
    ax = fig.add_axes([0.04,0.235,0.92,0.675]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.20,1.20); ax.set_ylim(-1.20,1.20)
    halo=[pe.withStroke(linewidth=2.6,foreground="white")]
    halo_d=[pe.withStroke(linewidth=2.6,foreground="#13486e")]

    ocean="#5bb4e8"; land="#f5ecd6"
    globe=Circle((0,0),1.0,fc=ocean,ec="none",zorder=1); ax.add_patch(globe)
    # graticule: 15deg thin, 30deg bolder
    for mer in range(-180,181,15):
        la=np.linspace(-90,90,181); x,y,c=ortho([mer]*181,la,lon0,lat0)
        x=np.where(c>=0,x,np.nan); y=np.where(c>=0,y,np.nan)
        ax.plot(x,y,color="white",lw=0.9 if mer%30==0 else 0.45,alpha=0.38,zorder=2)
    for par in range(-75,76,15):
        lo=np.linspace(-180,180,361); x,y,c=ortho(lo,[par]*361,lon0,lat0)
        x=np.where(c>=0,x,np.nan); y=np.where(c>=0,y,np.nan)
        ax.plot(x,y,color="white",lw=0.9 if par%30==0 else 0.45,alpha=0.38,zorder=2)
    # land
    for poly in LANDS:
        lo=[p[0] for p in poly]; la=[p[1] for p in poly]
        x,y,c=ortho(lo,la,lon0,lat0); r=np.hypot(x,y); back=c<0
        x=np.where(back,x/np.where(r==0,1,r),x); y=np.where(back,y/np.where(r==0,1,r),y)
        pg=Polygon(np.column_stack([x,y]),closed=True,fc=land,ec="#cda96a",lw=0.7,zorder=3)
        pg.set_clip_path(globe); ax.add_patch(pg)
    # vignette + glossy highlight
    yy,xx=np.mgrid[0:400,0:400]; rr=np.hypot(xx-200,yy-200)/200.0
    g=np.zeros((400,400,4)); g[...,0]=0.05;g[...,1]=0.28;g[...,2]=0.52
    g[...,3]=np.clip((rr-0.5)/0.5,0,1)*0.55
    im=ax.imshow(g,extent=[-1,1,-1,1],zorder=4,interpolation="bilinear"); im.set_clip_path(globe)
    gx=np.linspace(-1,1,400); GX,GY=np.meshgrid(gx,gx)
    hl=np.zeros((400,400,4)); hl[...,0:3]=1.0
    hl[...,3]=np.clip(0.44-np.hypot(GX+0.34,GY-0.34),0,0.44)*0.85
    imh=ax.imshow(hl,extent=[-1,1,-1,1],origin="lower",zorder=4.6,interpolation="bilinear"); imh.set_clip_path(globe)
    ax.add_patch(Circle((0,0),1.0,fc="none",ec="#2a7fb8",lw=3,zorder=5))

    # location names
    for lon,lat,txt,kind in PLACES:
        x,y,c=ortho([lon],[lat],lon0,lat0)
        if c[0]<=0: continue
        if kind=="land":
            ax.text(float(x[0]),float(y[0]),txt,fontsize=11,weight="bold",ha="center",va="center",
                    color="#6b5a33",zorder=6,path_effects=halo,linespacing=0.95)
        else:
            ax.text(float(x[0]),float(y[0]),txt,fontsize=9.5,style="italic",ha="center",va="center",
                    color="#ffffff",zorder=6,path_effects=halo_d,linespacing=0.95)

    # graticule degree labels
    for mer in range(-150,151,30):
        x,y,c=ortho([mer],[0],lon0,lat0)
        if c[0]>0:
            lab="0°" if mer==0 else f"{abs(mer)}°{'W' if mer<0 else 'E'}"
            ax.text(float(x[0]),float(y[0]),lab,fontsize=8.5,ha="center",va="center",
                    color="#13486e",zorder=6,path_effects=halo)
    for par in range(-60,61,30):
        x,y,c=ortho([lon0],[par],lon0,lat0)
        if c[0]>0:
            lab="0°" if par==0 else f"{abs(par)}°{'N' if par>0 else 'S'}"
            ax.text(float(x[0]),float(y[0]),lab,fontsize=8.5,ha="center",va="center",
                    color="#13486e",zorder=6,path_effects=halo)

    # north arrow (up along the central meridian)
    ax.annotate("",xy=(-1.10,0.66),xytext=(-1.10,0.40),arrowprops=dict(arrowstyle="-|>",color=INK,lw=2.2),zorder=7)
    ax.text(-1.10,0.71,"N",ha="center",fontsize=13,weight="bold",color=INK,zorder=7)

    # epicenter marker + callout
    px,py,_=ortho([-80.769],[7.587],lon0,lat0); px,py=float(px[0]),float(py[0])
    ax.plot([px],[py],marker="*",ms=21,mfc="#e21b12",mec="white",mew=1.3,zorder=8)
    ax.add_patch(Circle((px,py),0.06,fc="none",ec="#e21b12",lw=1.6,alpha=0.85,zorder=7))
    lx,ly=px+0.52,py+0.55
    ax.annotate("",xy=(px,py),xytext=(lx,ly),arrowprops=dict(arrowstyle="-",color=INK,lw=1.1),zorder=8)
    ax.text(lx+0.01,ly+0.01,"Azuero–Soná, PANAMA\n7.587°N, 80.769°W\nMw 7.7 · depth 12.6 km",
            fontsize=11,weight="bold",color=INK,va="bottom",
            bbox=dict(boxstyle="round,pad=0.38",fc="white",ec="#d8dde3"),zorder=9)

    # approximate scale bar (valid near image centre)
    def rho(k): return np.sin(k/6371.0)
    x0,yb=-0.33,-1.10; L=rho(2000)
    ax.plot([x0,x0+L],[yb,yb],color=INK,lw=2.4,zorder=7)
    for xx_ in (x0,x0+rho(1000),x0+L): ax.plot([xx_,xx_],[yb-0.028,yb+0.028],color=INK,lw=2.4,zorder=7)
    ax.text(x0,yb+0.055,"0",ha="center",fontsize=9); ax.text(x0+rho(1000),yb+0.055,"1000",ha="center",fontsize=9)
    ax.text(x0+L,yb+0.055,"2000 km",ha="center",fontsize=9)
    ax.text(x0+L/2,yb-0.075,"approximate scale near image centre",ha="center",fontsize=8,style="italic",color=MUT)

    fig.text(0.04,0.045,"Orthographic hemisphere · graticule every 30° · epicenter USGS/GFZ "
             "· basemap schematic for science communication",fontsize=9,color="#9aa3ad",family="monospace")
    fig.savefig(OUT+"panama_globe_publication.png",dpi=200,facecolor="white")
    plt.close(fig); print("saved panama_globe_publication.png")

# ---------------------------------------------------------------- time-series
def render_timeseries():
    rng=np.random.default_rng(20261009)
    start=np.datetime64("2025-04-01"); end=np.datetime64("2027-03-15")
    days=np.arange(0,(end-start).astype(int)+1,12)
    dates=start+days.astype("timedelta64[D]")
    eq=(np.datetime64("2026-10-09")-start).astype(int)
    coseis,afterAmp,tau,inter=-19.0,-4.2,30.0,0.9/365
    base=inter*days.astype(float)
    post=days>=eq
    base=base+np.where(post,coseis+afterAmp*(1-np.exp(-(days-eq)/tau)),0.0)
    val=base+(rng.random(len(days))-0.5)*0.85
    err=0.4+rng.random(len(days))*0.25

    fig=plt.figure(figsize=(12,5.4),dpi=150); fig.patch.set_facecolor("white")
    ax=fig.add_axes([0.085,0.16,0.885,0.70])
    xd=dates.astype("datetime64[D]").astype("O")
    import datetime
    eqd=datetime.date(2026,10,9)
    ax.axhline(0,color="#c9ced6",lw=1.3,zorder=1)
    ax.axvline(eqd,color=ACC,lw=1.4,ls=(0,(4,3)),zorder=2)
    pre=dates<np.datetime64("2026-10-09");
    ax.plot(np.array(xd)[pre],val[pre],color=ACC,lw=2,zorder=3)
    ax.plot(np.array(xd)[~pre],val[~pre],color=ACC,lw=2,zorder=3)
    ax.errorbar(xd,val,yerr=err,fmt="o",ms=5,mfc="white",mec=ACC,mew=1.5,
                ecolor="#9aa3ad",elinewidth=1,capsize=0,zorder=4)
    ax.annotate(f"coseismic step\n{coseis:.0f} cm",xy=(eqd,coseis/2),xytext=(datetime.date(2026,4,1),-9),
                fontsize=11,color=MUT,ha="left",
                arrowprops=dict(arrowstyle="-",color=MUT,lw=1))
    ax.text(eqd,2.5,"9 Oct 2026  Mw 7.7",color=ACC,fontsize=10.5,ha="right",family="monospace")
    ax.set_ylim(-25,4); ax.set_ylabel("LOS displacement (cm)",fontsize=12,color=INK)
    ax.tick_params(labelsize=10.5,color="#aab")
    for s in ["top","right"]: ax.spines[s].set_visible(False)
    for s in ["left","bottom"]: ax.spines[s].set_edgecolor("#c9ced6")
    ax.grid(axis="y",color="#eef0f3",lw=1)
    fig.text(0.085,0.95,"Cumulative line-of-sight displacement at a near-fault point",
             fontsize=15,weight="bold",color=INK)
    fig.text(0.085,0.905,"Sentinel-1 C-band (12-day), modeled · coseismic offset + post-seismic afterslip · Azuero–Soná Mw 7.7, Panama",
             fontsize=10.5,color=MUT,family="monospace")
    fig.savefig(OUT+"panama_timeseries.png",dpi=150,facecolor="white")
    plt.close(fig); print("saved panama_timeseries.png")

render_globe_pub()
print("DONE")
