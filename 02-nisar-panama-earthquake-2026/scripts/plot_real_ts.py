#!/usr/bin/env python3
"""Publication time-series figure from the REAL NISAR GUNW chain (timeseries_real.json)."""
import json, datetime, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT="/Users/priyankashukla/Documents/miscellaneous/"
d=json.load(open(OUT+"timeseries_real.json"))
INK="#15202b"; MUT="#5c6773"; ACC="#d6342a"

dates=[datetime.date(int(s[:4]),int(s[4:6]),int(s[6:8])) for s in d["dates"]]
disp=np.array(d["disp"]); win=np.array(d["err"])
err=np.sqrt(win**2+5.0**2)                      # add ~5 cm atmospheric uncertainty (honest)
eq=datetime.date(2026,10,9)

fig=plt.figure(figsize=(12,5.6),dpi=160); fig.patch.set_facecolor("white")
ax=fig.add_axes([0.085,0.17,0.885,0.66])
ax.axhline(0,color="#c9ced6",lw=1.2,zorder=1)
ax.axvline(eq,color=ACC,lw=1.5,ls=(0,(4,3)),zorder=2)
# split line at the quake (coseismic step is a discontinuity, not a trend)
pre=[i for i,x in enumerate(dates) if x<=datetime.date(2026,9,27)]
post=[i for i,x in enumerate(dates) if x>=datetime.date(2026,10,9)]
ax.plot([dates[i] for i in pre],disp[pre],color=ACC,lw=2,zorder=3)
ax.plot([dates[i] for i in post],disp[post],color=ACC,lw=2,zorder=3)
ax.errorbar(dates,disp,yerr=err,fmt="o",ms=7,mfc="white",mec=ACC,mew=1.8,
            ecolor="#9aa3ad",elinewidth=1.3,capsize=3,zorder=4)
# coseismic step annotation
i0=d["dates"].index("20260927"); i1=d["dates"].index("20261009")
step=disp[i1]-disp[i0]
ax.annotate("",xy=(dates[i1],disp[i1]),xytext=(dates[i1],disp[i0]),
            arrowprops=dict(arrowstyle="-|>",color=INK,lw=1.6),zorder=5)
ax.text(dates[i1],(disp[i0]+disp[i1])/2,"  coseismic step\n  +%.0f cm"%step,
        fontsize=11,color=INK,weight="bold",va="center")
ax.text(eq,disp.max()*1.17,"9 Oct 2026  ·  Mw 7.7",color=ACC,fontsize=11,ha="right",family="monospace")
# labels for each point
for x,yv in zip(dates,disp):
    ax.annotate("%+.0f"%yv,(x,yv),textcoords="offset points",xytext=(0,11),
                ha="center",fontsize=8.5,color=MUT)
ax.set_ylim(-20,disp.max()*1.28); ax.set_ylabel("Cumulative line-of-sight displacement (cm)",fontsize=12,color=INK)
ax.tick_params(labelsize=10.5,color="#aab")
for s in ["top","right"]: ax.spines[s].set_visible(False)
for s in ["left","bottom"]: ax.spines[s].set_edgecolor("#c9ced6")
ax.grid(axis="y",color="#eef0f3",lw=1)
import matplotlib.dates as mdates
ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
fig.text(0.085,0.95,"Cumulative line-of-sight displacement at a near-fault point",
         fontsize=15,weight="bold",color=INK)
fig.text(0.085,0.905,"NISAR Geocoded Unwrapped Interferogram  ·  12-day chain  ·  7.42°N, 80.88°W "
         "(~22 km SSW of epicenter)  ·  descending path 141",fontsize=9,color=MUT,family="monospace")
fig.text(0.5,0.03,"Data: NISAR (NASA–ISRO SAR) Level-2 Geocoded Unwrapped Interferogram (provisional)  ·  "
         "line-of-sight, scene-median referenced  ·  pre/post scatter from atmospheric delay (uncorrected)",
         fontsize=7.5,color="#9aa3ad",family="monospace",ha="center")
fig.savefig(OUT+"panama_REAL_timeseries.png",dpi=160,facecolor="white",bbox_inches="tight")
print("saved panama_REAL_timeseries.png  | coseismic step = %.1f cm"%step)
