from fg import *
import sys,time
form=sys.argv[1]
Ls=np.array([22,26,30,33,36,40,45,52]) /1e3 if form=="A" else np.array([50,60,70,75,80,85,90,100,115])/1e3
tabs=[T(outside_tab(L) if form=="A" else fat_tab(L)) for L in Ls]
def run(name,**k):
    c0,p0,d0,_=solve(None,**k); c=np.array([solve(t,**k)[0] for t in tabs]); y=c-min(c0,c.min())
    i=max(int(np.argmin(c)),0) if c.min()<c0 else 0
    lim=[]
    for r in (3.84,6.17):
        j=[n for n in range(i,len(Ls)-1) if y[n]<=r<y[n+1]]
        lim.append(np.exp(np.interp(np.sqrt(r),np.sqrt(np.maximum(y[j[0]:j[0]+2],0)),np.log(Ls[j[0]:j[0]+2])))*1e3 if j else np.nan)
    print(f"{name:42s} Newton {c0:.2f} shift {p0[0]*1e3:+.1f} scale {p0[1]:.4f} d {np.round(d0*1e3)} | min-Newton {c.min()-c0:+.2f} | limits {lim[0]:.1f} {lim[1]:.1f}",flush=True)
print(form,F.ERAS*1e3)
run("as used, exact off-centre")
run("distances float freely",sd=np.inf)
run("distances float, prior 20 um",sd=.02)
for s in (-10,-5,-3.1,3.1,5,10): run(f"gap zero moved {s} um",shift0=s/1e3)
g=F.SIG.copy(); g[0]=.05; run("gap shift free",sig=g)
run("gap shift and distances free",sig=g,sd=np.inf)
g2=g.copy(); g2[1]=.05; run("gap, scale, distances free",sig=g2,sd=np.inf)
run("no gap-error term",gaperr=False)
run("no gap-error term, distances free",gaperr=False,sd=np.inf)
one=np.arange(95); 
S=F.D["s"]
for smin in (55,60,70): run(f"gaps under {smin} dropped, distances free",mask=np.repeat((S>smin)[:,None],3,1),sd=np.inf)
# finer eras: cut each stretch of runs further
r=F.D["run"]; E8=np.unique(np.digitize(r,[6348,6500,6600,6722,6760,6795,6850,6950]),return_inverse=True)[1]
d8=np.array([F.R[E8==i].mean() for i in range(E8.max()+1)]); run(f"{len(d8)} stretches, distances free",eranum=E8,d0=d8,sd=np.inf)
m=np.ones((95,3),bool); m[:,0]=False; run("120 left out",mask=m)
