"""Post hoc (after opening his table): how much do the unstated choices (tube radius, bin, fit range) move the fitted slope? Uses the raw runs of sim.py."""
import sys,os,glob,numpy as np; from kernels import *
K=os.environ["KZ_CACHE"]; NM=[k+m for k in A for m in "nV"]
C=np.loadtxt(sys.argv[1],delimiter=",",skiprows=1)
print("slopes of his own figure data:",{n:(round(np.polyfit(C[:,0],np.log(C[:,i]),1)[0],3),round(np.polyfit(C[:-1,0],np.log(C[:-1,i]),1)[0],3)) for i,n in ((1,"BD"),(2,"K5"),(3,"K7"))},"(all windows, without the last); BD from 6.9 on:",round(np.polyfit(C[3:,0],np.log(C[3:,1]),1)[0],3))
def slope(nk,eps,rho,dt,lo,hi,kind,narrow=None):
    q=eps**.25; o=[]
    for fn in sorted(glob.glob(K+f"/raw_{nk:g}_{eps:g}_*.npy")):
        d=np.load(fn); t=d[:,0]*q; tube=((d[:,1:4]**2).sum(1)**.5*q<rho); y=[]; cs=np.arange(lo,hi+.1,1.25)
        for c in cs:
            w=tube&(t>=c-.625)&(t<c+.625); b=((t-(c-.625))/dt).astype(int); p=d[:,4:]
            y.append(np.sqrt((np.array([np.median(p[w&(b==j)],0) for j in range(round(1.25/dt)) if (w&(b==j)).sum()>0])**2).mean(0)) if kind=="med" else np.sqrt((p[w]**2).mean(0)))
        o.append(np.polyfit(cs,np.log(y),1)[0])
    o=np.array(o)
    return (len(o),o.mean(0),o.std(0,ddof=1)/len(o)**.5 if len(o)>1 else 0*o[0]) if len(o) else (0,0,0)
for nk,eps,hi in ((1000,.01,8.125),(1000,.03,8.125),(3000,.03,10.625),(3000,.1,10.625),(3000,.3,10.625)):
    for kind,rho,dt,lo,h2 in (("med",1.5,.125,3.125,hi),("med",1.,.125,3.125,hi),("med",2.,.125,3.125,hi),("med",2.5,.125,3.125,hi),("med",1.5,.125,1.875,hi),("med",1.5,.125,3.125,hi-1.25),("elt",1.5,0,3.125,hi),("elt",1.5,0,hi-3.75,hi)):
        n,m,e=slope(nk,eps,rho,dt,lo,h2,kind)
        if n: print(f"n_k {nk} eps {eps} ({n}) {'median tube' if kind=='med' else 'element rms'} r<{rho} bin {dt} windows {lo}-{h2}: "+"  ".join("%s %+.2f(%.2f)"%(NM[i],m[i],e[i]) for i in (2,3,4,5,0)))
print("amplitudes at n_k 3000, eps 0.03 against his figure data")
for rho in (1.5,2.,2.5):
    o=[]
    for fn in sorted(glob.glob(K+"/raw_3000_0.03_*.npy")):
        d=np.load(fn); t=d[:,0]*.03**.25; tube=((d[:,1:4]**2).sum(1)**.5*.03**.25<rho); y=[]
        for c in C[:,0]:
            w=tube&(t>=c-.625)&(t<c+.625); b=((t-(c-.625))/.125).astype(int); y.append(np.sqrt((np.array([np.median(d[w&(b==j),4:],0) for j in range(10) if (w&(b==j)).any()])**2).mean(0)))
        o.append(y)
    m=np.exp(np.log(np.array(o)).mean(0)); print(" r<%.1f"%rho," | ".join(n+" "+" ".join("%.3f"%x for x in m[:,i]) for n,i in (("BD",0),("K5",2),("K7",4))))
print(" his   "," | ".join(n+" "+" ".join("%.3f"%x for x in C[:,i]) for n,i in (("BD",1),("K5",2),("K7",3))))
