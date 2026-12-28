# Method A near marginal points: nested classification approaching (phi0,u) of method B from both sides; r read at min P
from shoot import *
import numpy as np
for De,x,p,u,r in ((4,'0.81',.57642389,.677058,1.49892235),(5,'0.92',.43022151,.746003,1.20289687),(6,'1.0',.31799840,.768416,1.28445705),(12,'1.2',.12516374,.875137,1.66037746)):
    D_.setp(De,x,1e-12)
    for d in (1e-3,1e-4,1e-5,1e-6):
        best=None
        for sgn in (-1,1):
            uu=u*(1+sgn*d)*De;ps=p*(1+np.linspace(-20,20,400)*d);c=[D_.cls(a,uu) for a in ps]
            for k in range(399):
                if c[k]!=c[k+1] and 1 in (c[k],c[k+1]):
                    a,b=ps[k],ps[k+1];ca=c[k]
                    for _ in range(60):
                        m=(a+b)/2
                        if D_.cls(m,uu)==ca:a=m
                        else:b=m
                    t=D_.traj(a,uu);w=np.where(t[:,2]>0,t[:,2],9);j=np.argmin(w)
                    if best is None or w[j]<best[0]: best=(w[j],t[j,1],a)
        print('D=%d x=%s offset=%.0e min P=%.1e r=%.5f (BVP %.5f)'%(De,x,d,best[0],best[1],r) if best else (De,d,'none'))
from cross import tri
