"""Averages of state4.txt over webs, next to the same recipes in smooth space (cont4.py)."""
import re,numpy as np
from cont4 import cont
d={}
for l in open('state4.txt'):
    a=[float(x) for x in re.findall(r'[-]?\d+\.\d+|(?<=N=)\d+',l)]; d.setdefault(int(a[0]),[]).append((a[1],np.array(a[4:]).reshape(4,5)))
print("columns: W(x,x) | blob variance over ordinary vacuum, widths 1, 1.5, 2.5, 4")
for N in sorted(d):
    T=np.mean([t for t,_ in d[N]]); x=np.array([m for _,m in d[N]]); n=len(x); f=lambda y:" ".join(f"{u:.4f}+-{v:.4f}" for u,v in zip(np.atleast_1d(y.mean(0)),np.atleast_1d(y.std(0,ddof=1)/n**.5)))
    c=np.mean([cont(T,h) for h in (.35,.3)],0); print(f"\nN={N} T={T:.2f} webs={n}")
    for i,nm in enumerate(("links SJ","links smooth first","averaged rule SJ","averaged rule smooth first")): print(f"  {nm:27s} {f(x[:,i])}")
    for i,nm in enumerate(("SJ","smooth first")): print(f"  smooth space {nm:14s} ---- "+" ".join(f"{u:.4f}" for u in c[i]))
    e=x[:,1,1:]-x[:,3,1:]; s=x[:,0,1:]-x[:,2,1:]; print("  excess over averaged rule on the same points: SJ",f(s),"| smooth first",f(e),"| ratio of means"," ".join(f"{u:.2f}" for u in e.mean(0)/s.mean(0)))
    e=x[:,1,1:]-c[1]; s=x[:,0,1:]-c[0]; print("  excess over smooth space: SJ",f(s),"| smooth first",f(e)); print("  links/averaged rule, smooth first",f(x[:,1,1:]/x[:,3,1:]),flush=True)
