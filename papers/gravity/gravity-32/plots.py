"""Figures for Gravity 32. Every number is copied from the reports in explorations/charge-limit; the curves marked 'formula' are computed here.
Run: python plots.py"""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"sans-serif","font.size":9.5,"axes.edgecolor":"#8a8a85","axes.labelcolor":"#33332f","xtick.color":"#52514e","ytick.color":"#52514e","axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.7,"pdf.fonttype":42})
B,O,G,INK,MUT="#2a78d6","#eb6834","#1baa7a","#22221f","#6b6a66"
line=lambda D:np.sqrt(2*D*(D-3)+3)

# 1. fold charge for Delta=2, n=8, against published curves read from figures
f,ax=plt.subplots(figsize=(6.6,3.35))
a=[8.5,9,9.5,9.7,9.8,9.9,10,11,12]; q=[.95523,.97473,.98138,.98213,.98220,.98208,.98180,.97363,.96010]          # light/referee/REPORT.md
from scipy.interpolate import PchipInterpolator as P
x=np.linspace(8.5,12,300); ax.plot(x,P(a,q)(x),color=B,lw=2); ax.plot(a,q,"o",color=B,ms=6,mec="white",mew=1,label="This work (turning point of the family)")
s=[8.5,9,9.5,9.8,10,10.25,10.5,10.75,11]; t=[.956,.976,.985,.990,.992,.994,.996,.997,.998]                         # light/PRIOR-WORK.md
ax.plot(s,t,"--s",color=O,lw=1.4,ms=5,mec="white",mew=.8,label="arXiv:2008.02513, read from its figure")
u=[8.5,9,9.4,9.5,9.6,9.7,9.8,9.9,10]; v=[.9550,.9777,.9890,.9910,.9925,.9937,.9945,.9949,.9950]
ax.plot(u,v,":^",color=G,lw=1.4,ms=5,mec="white",mew=.8,label="arXiv:1709.07880, read from its figure")
ax.axhline(1,color=MUT,lw=1); ax.text(12.02,1.0013,"weak gravity charge",ha="right",va="bottom",fontsize=8.5,color=INK)
ax.annotate("peak 0.982",(9.8,.9822),(9.95,.9715),fontsize=8.5,color=INK,arrowprops=dict(arrowstyle="-",color=MUT,lw=.7))
ax.set(xlabel="Strength of the edge field, $a$",ylabel="Critical charge, $q/\\Delta$",ylim=(.95,1.006),xlim=(8.4,12.1)); ax.grid(axis="y",color="#e6e5e0",lw=.6); ax.set_axisbelow(True)
ax.legend(frameon=False,fontsize=8.3,loc="lower center",bbox_to_anchor=(.42,0)); f.tight_layout(); f.savefig("fold.pdf")

# 2. peaks (left) and endings (right) against Delta
f,(ax,bx)=plt.subplots(1,2,figsize=(7.1,3.5),width_ratios=[1,1.15])
ax.axhline(1,color=MUT,lw=1); ax.text(1.75,1.0004,"weak gravity charge",fontsize=8.2,color=INK,va="bottom")
ax.plot([2,4,5,6,7],[.9822,.98566,.99513,.99990,1.00218],"--D",color=G,ms=5,lw=1.2,mec="white",mew=.8,label="$1/r^8$ edge field")
ax.plot([2,4,5,6],[.98704,.98990,.99795,1.00178],"-o",color=B,ms=6.5,lw=1.6,mec="white",mew=1,label="best edge field found")
ax.axvline(3+6**.5,color=MUT,lw=.8,ls=":"); ax.text(5.4,.9805,"5.45",fontsize=8.2,color=INK,ha="right")
ax.set(title="Peak of the critical charge",xlabel="Lowest energy, $\\Delta$",ylabel="Charge, $q/\\Delta$",xlim=(1.6,7.4),ylim=(.98,1.0062)); ax.legend(frameon=False,fontsize=8.2,loc="upper left")
D=np.linspace(4.9,10.8,300); bx.plot(D,line(D)/D,color=INK,lw=1.6); bx.axhline(1,color=MUT,lw=1)
bx.text(10.75,1.157,"large black\nhole charge",fontsize=8.2,color=INK,ha="right",va="top"); bx.text(10.75,.996,"weak gravity charge",fontsize=8.2,color=INK,ha="right",va="top")
bx.plot([6,8,8,8,8,8,8,8,10],[1,1,1.005,1.01,1.02,1.05,1.10,1.12,1.02],"s",color=O,ms=5.5,mec="white",mew=.8,label="ends in an endless throat")
bx.plot([8,8,8],[1.15,1.16,1.20],"^",color=B,ms=7,mec="white",mew=.8,label="still going when we stopped")
bx.set(title="What happens at stronger fields",xlabel="Lowest energy, $\\Delta$",xlim=(4.8,10.9),ylim=(.95,1.27)); bx.legend(frameon=False,fontsize=8.2,loc="upper left")
for z in (ax,bx): z.grid(axis="y",color="#e6e5e0",lw=.6); z.set_axisbelow(True); z.title.set_fontsize(9.5)
f.tight_layout(); f.savefig("map.pdf")

# 3. throat radius against charge, Delta=8
def rmin(q,D):                                   # formula: larger root of nu^2=0
    m2=D*(D-3); b=3+m2-q*q; c=9+6*m2-3*q*q; X=2*(-b-np.sqrt(b*b-c)); return 1/np.sqrt(X)
f,ax=plt.subplots(figsize=(6.6,3.4)); L=line(8)/8; k=np.linspace(1,L-2e-4,600); ax.plot(k,rmin(8*k,8),color=INK,lw=1.6,label="Smallest stable throat (formula)")
ax.errorbar([1,1.005,1.01,1.02,1.05,1.10,1.12],[.6215,.6420,.6629,.7067,.8621,1.442,2.32],yerr=[2e-4,2e-4,3e-4,1e-4,4e-4,3e-3,.06],fmt="s",color=O,ms=6,mec="white",mew=.8,elinewidth=1,label="Full solutions, extrapolated to an endless throat")
ax.axvline(L,color=MUT,lw=1,ls="--"); ax.text(L-.0015,3.25,"large black hole charge",rotation=90,ha="right",va="top",fontsize=8.5,color=INK)
ax.set(xlabel="Charge, $q/\\Delta$, for $\\Delta=8$",ylabel="Throat radius, $r_0/L$",ylim=(.4,3.4),xlim=(.995,1.145)); ax.grid(axis="y",color="#e6e5e0",lw=.6); ax.set_axisbelow(True)
ax.legend(frameon=False,fontsize=8.3,loc="upper left"); f.tight_layout(); f.savefig("throat.pdf")
print("line/Delta:",[(d,round(line(d)/d,4)) for d in (5,6,7,8,10)],"crossing",3+6**.5,"rmin",[round(float(rmin(8*c,8)),4) for c in (1,1.02,1.05,1.1,1.12)],round(float(rmin(6,6)),4))
