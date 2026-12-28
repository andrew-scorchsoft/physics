"""Theorem 1, D=4 slab with a periodic space (L=2T, so no wrap-around): moments and least average, against the proof's constants."""
import numpy as np,sys
from webs import *
rng=np.random.default_rng(5)
print("T  N   trA2/(N k^2 T^2) [5.13]  trA4/(N k^4 T^4) [278.6]  retraced part [55.3]  least avg W/(kT): from trace, Hoelder floor, CS ceiling")
for T,reps in ((3,6),(4,3),(5,1),(6.5,1),(8,1)):
    r=[]
    for _ in range(reps):
        p=slab(T,2*T,rng); N=len(p); D=Delta(p,2*T); d=np.asarray(abs(D).sum(1)).ravel()
        x=rng.choice(N,min(N,400),replace=False); E=np.zeros((N,len(x)));E[x,np.arange(len(x))]=1
        c=(D@(D@E)); m2=d.mean(); m4=(c**2).sum()/len(x); re=2*(d**2).mean()-m2
        if N<6000: tr=np.abs(np.linalg.eigvalsh(1j*D.toarray())).sum()/2/N
        else: tr=np.mean([absform(D,rng.choice([-1.,1.],N),40)/2/N for _ in range(4)])
        r.append([N,m2/T**2,m4/T**4,re/T**4,tr/T,.5*m2**1.5/m4**.5/T,.5*m2**.5/T])
    print(T,*np.round(np.mean(r,0),3),flush=True)
