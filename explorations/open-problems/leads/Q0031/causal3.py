import numpy as np, mpmath as mp
from causal import *; from causal2 import x,gcut,count,consts
from scipy.linalg import null_space
rng=np.random.default_rng(0)
for N in (4,5,6,7):
    A,av=consts(N); b0=np.linalg.lstsq(A,np.array([0,0,0,-1.]),rcond=None)[0]; K=null_space(A,rcond=1e-10); G=gcut(N)
    c={}; ex={}
    M=6000 if N>4 else 3000
    for i in range(M):
        v=K@(rng.standard_normal(K.shape[1])*10**rng.uniform(-1,3.5)); b=b0+v; a=av@b
        if abs(a)<1e-3: continue
        n=int(round(count(a+G@b)[0])); c[n]=c.get(n,0)+1
        if n==0 and (n not in ex or np.abs(b).max()<np.abs(ex[n][1]).max()): ex[n]=(a,b)
    print(N,K.shape[1],c,ex.get(0),flush=True)
