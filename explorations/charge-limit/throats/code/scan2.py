# exhaustive look for AdS2 near-approaches at Delta=2: min over trajectory of distance to a nu^2>=0 throat
import sys;from shoot import *
De=float(sys.argv[1]);m2=De*(De-3)
for x in sys.argv[2:]:
    L=Lib('libd2.so');L.setp(De,x,1e-9);q=float(x)*De;best=[]
    for p in np.geomspace(.05,8,120):
        for u in np.geomspace(1e-4,1.6,160)*De:
            t=L.traj(p,u)
            r,P,k,E,B,f,g=t[:,1:].T;nu2=.25+(m2-(q*B)**2)/k**2
            w=np.abs(P)+np.abs(1/r**2+6-k*k)/6+f*f+g*g+(nu2<-.02)*9+(k<0)*9
            j=np.argmin(w);best.append((w[j],p,u/De,r[j],nu2[j]))
    best.sort();print(x,[tuple(np.round([float(a) for a in b],4)) for b in best[:4]],flush=True)
