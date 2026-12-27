"""coarse-grained field: 4D Gaussian window of width s (in lk) in a fixed frame, homogeneous start, mean = 1. Is the averaged field quiet?"""
import numpy as np, glob, sys
rng=np.random.default_rng(0); L=[]
for fn in sorted(glob.glob(sys.argv[1])):
    a=np.fromfile(fn); N,no=int(a[0]),int(a[1]); L.append((a[3:3+4*N].reshape(N,4),a[3+4*N:].reshape(N,no))); T=a[2]
for i,e in ((1,.3),(2,.1),(3,.03)):
    lk=e**-.25
    for s in (0,.75,1.25):
        out=[]
        for t0 in np.arange(3,11,1.):
            v=[];n=[]
            for p,ph in L:
                f0=(ph[:,i]-1)
                if s==0: v.append(np.mean(f0[abs(p[:,0]-t0)<.3]**2)); continue
                S=s*lk; Rm=max(T-t0-1.5*S,0)
                if t0-1.5*S<0: continue
                for _ in range(12):
                    c=rng.normal(size=3); c*=Rm*rng.random()**(1/3)/np.linalg.norm(c)
                    w=np.exp(-((p[:,0]-t0)**2+((p[:,1:]-c)**2).sum(1))/2/S**2); W=w.sum(); v.append((w@f0/W)**2); n.append(W*W/(w@w))
            if v: out.append("t%.0f %.3g"%(t0,np.mean(v)))
        print("eps",e,"window",s,"lk  mean-square deviation:"," ".join(out),"" if not n else " eff. no. of points %.0f"%np.mean(n))
