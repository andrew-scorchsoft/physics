"""Figure 1 of the paper: two 2D fields with mass 1 and the same average, very different noise.
Exact curves from theory2d.py; points from fixed_interval.cpp (my.out). Nothing is fitted."""
import sys,re,numpy as np,matplotlib; matplotlib.use("pdf"); import matplotlib.pyplot as plt
from theory2d import direct; import mpmath as mp; mp.mp.dps=50
from scipy.special import j0
out=sys.argv[1]; ink="#173348"; mut="#5c7080"; A="#2a78d6"; B="#eb6834"
t=np.arange(1,601)/10.
D=[float(mp.sqrt(direct(float(x))[0])) for x in t]
# one resolvent, many times
M=600; mu=mp.mpf(1); fac=[mp.factorial(k) for k in range(M+1)]
q=[(-mu)**k*mp.binomial(2*k,k)/4/mp.mpf(2)**k for k in range(M)]; r=[mp.mpf(0)]*M
for n in range(M): r[n]=q[n]+mp.fdot(q[:n],r[n-1::-1] if n else [])
co=[r[n]/fac[n]**2 for n in range(M)][::-1]; I=[float(mp.sqrt(mp.polyval(co,mp.mpf(float(x))**2/2))) for x in t]
assert abs(I[list(t).index(40.)]**2/158.845-1)<1e-4
P={}
for l in open("fixed_interval.out"):
    if l.startswith("tau"): T=float(l.split()[1])
    m=re.search(r"inserted (\S+) .*E G\^2 (\S+) \+- (\S+)",l)
    if m: P.setdefault(m[1],[]).append((T,float(m[2])**.5,float(m[3])/2/float(m[2])**.5))
plt.rcParams.update({"font.family":"sans-serif","font.size":9,"text.color":ink,"axes.labelcolor":ink,"xtick.color":mut,"ytick.color":mut,"axes.edgecolor":"#c9d3da","pdf.fonttype":42})
f,a=plt.subplots(figsize=(6.4,3.3)); a.set_yscale("log"); a.grid(axis="y",color="#e4eaee",lw=.6); a.set_axisbelow(True)
for s in ("top","right"): a.spines[s].set_visible(False)
tt=np.arange(1,6001)/100.; a.plot(tt,np.abs(j0(tt))/2,color="#b4bfc7",lw=.9,zorder=1); a.plot(t,D,color=A,lw=2); a.plot(t,I,color=B,lw=2)
for k,c in (("0.00",A),("1.00",B)):
    x,y,e=map(np.array,zip(*P[k])); a.errorbar(x,y,yerr=e,fmt="o",ms=6,mfc=c,mec="white",mew=1,ecolor=c,zorder=5)
a.set_ylim(2e-3,600); a.set_xlim(0,61); a.set_xlabel("proper time from the source, in units of 1/m"); a.set_ylabel("size of the field")
a.text(31,30,"mass added by repeated insertion",ha="right",va="bottom",color=ink); a.text(33,.17,"mass built into the kernel",ha="left",va="bottom",color=ink); a.text(33,.10,"grey: the average, the same for both",ha="left",va="bottom",color=mut,fontsize=8)
f.tight_layout(pad=.4); f.savefig(out)
