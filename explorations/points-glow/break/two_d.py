"""Contrast: two dimensions, chain rule R=C/2 with mass (hop-stop series). Does w settle?"""
from lib import *
import numpy as np
for m in(0.,.3,.6):
  for N,Rp in((250,12),(500,10),(1000,8),(2000,5),(4000,2)):
    acc=[]
    for r in range(Rp):
        rng=np.random.default_rng(N+r);T=(2*N)**.5;u=rng.uniform(-1,1,(N,2))*T/2;t=u.sum(1)/2;k=np.argsort(t);u=u[k]
        C=((u[:,None,0]>u[None,:,0])&(u[:,None,1]>u[None,:,1])).astype(float)
        R=sl.solve_triangular(np.eye(N)+.5*m*m*C,.5*C,lower=True) if m else .5*C
        D=R-R.T;Ab,_,_=absD(D);h=np.prod(np.cos(np.pi*u/T)**2,1);mid=(abs(u)<T/4).all(1);d=Ab.diagonal()/2
        acc.append([d[mid].mean(),d.max()]+[f for k in(3,4) for f in(quad(h,Ab,D,k)/(h@h),(h*h*d**k).sum()/(h@h))])
    a=np.mean(acc,0);print(f"2D m={m} N={N} T={T:.1f} w_mid={a[0]:.4f}+-{np.std(acc,0)[0]/max(1,Rp-1)**.5:.4f} wmax={a[1]:.3f} phi3 {a[2]:.3e}/{a[3]:.3e} phi4 {a[4]:.3e}/{a[5]:.3e}",flush=True)
