"""Theorem 3, D=4 links, SJ state. Is the noise in a smooth average white at every blob size, and does it grow like T at each?
Blob: Gaussian of width sigma in t and space, times cos(q x), q=5/sigma. On-shell waves are then down by e^-12 in power (with q=2.5/sigma it was only 0.04, and the ordinary vacuum leaked in). Noise per point = var/sum f^2, divided by kappa."""
import numpy as np,sys
from webs import *
rng=np.random.default_rng(11)
print("T N | sampled W(x,x) near the middle | noise per point for sigma=1,1.5,2,3 | spread over webs of each | second moment f.A^2f over its x=x' part (units k^2), same sigmas")
for T,reps in ((10.,8),(14.,6),(18.,4),(22.,2)):
    r=[]
    for _ in range(reps):
        p=diamond(T,rng);N=len(p);D=Delta(p);R=np.linalg.norm(p,axis=1);row=[]
        c=np.flatnonzero(R<1.5); c=rng.choice(c,min(8,len(c)),replace=False); w=0
        for i in c: e=np.zeros(N);e[i]=1;w+=absform(D,e,40)/2/len(c)
        row.append(w); d=np.asarray(abs(D).sum(1)).ravel(); rat=[]
        for s in (1,1.5,2,3):
            f=np.exp(-R**2/2/s**2); v=0; m=0
            for ax in (1,2,3): g=f*np.cos(5*p[:,ax]/s); v+=absform(D,g,40)/2/(g@g)/3; m+=((D@g)**2).sum()/((g*g)@d)/3
            row.append(v);rat.append(m)
        r.append(row+rat)
    r=np.array(r);m=r.mean(0);s=r.std(0,ddof=1)/np.sqrt(reps)
    print(T,N,"|",np.round(m[0]*KAP,3),"|",np.round(m[1:5]*KAP,3),"|",np.round(s[1:5]*KAP,3),"|",np.round(m[5:],2),"| noise/T",np.round(m[1:5]*KAP/T,4),flush=True)
