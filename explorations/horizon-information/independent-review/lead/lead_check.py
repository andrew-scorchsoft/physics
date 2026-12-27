"""Lead reviewer's own checks for Gravity 27 (r_h = 1). Takes a few seconds; O(1/N^2) grid error.
1. sup ||h' + h/2|| / ||h'|| over h(0)=0 on [0,d], squared, should be sec^2(theta), theta tan theta = d/2.
   With the manuscript's inequality |J'| <= a + h/2 and ||a||^2 <= 2M this gives M/I >= cos^2(theta).
2. 4 * min int u'^2 / int u^2 on [0,1] for the four end conditions (low-frequency limit)."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
def theta(d): return brentq(lambda t: t*np.tan(t)-d/2, 1e-9, np.pi/2-1e-12)
n=600
for d in (1,4,12,60,1000):
    dx=d/n; V=np.tril(np.ones((n,n)))*dx; V-=np.eye(n)*dx/2      # midpoint Volterra operator
    s=np.linalg.svd(np.eye(n)+V/2,compute_uv=False)[0]
    t=theta(d)
    print(f"d={d:5d}  SVD {s**-2:.6g}  cos^2 {np.cos(t)**2:.6g}  paper(1+d/pi)^-2 {(1+d/np.pi)**-2:.6g}  exp(-d/4) {np.exp(-d/4):.3g}")
x=brentq(lambda d: np.exp(-d/4)-np.cos(theta(d))**2, .5, 40); print("exp bound is better only below d =",round(x,3))
N=300; h=1/N
K=(2*np.eye(N+1)-np.eye(N+1,k=1)-np.eye(N+1,k=-1))/h; K[0,0]=K[N,N]=1/h
W=np.full(N+1,h); W[0]=W[N]=h/2; B=np.diag(W)
def least(right,mean):
    idx=np.arange(1,N+1) if right=="free" else np.arange(1,N)
    A=K[np.ix_(idx,idx)]; M=B[np.ix_(idx,idx)]
    if mean:                                          # project onto zero mean
        Q=np.linalg.svd(W[idx][None,:])[2][1:].T; A=Q.T@A@Q; M=Q.T@M@Q
    return 4*eigh(A,M,eigvals_only=True,subset_by_index=[0,0])[0]
k=brentq(lambda k:np.tan(k)-k,4.4,4.6)
for lab,r,m,e in (("field free, read at end","free",0,np.pi**2),("field returns, read at end","free",1,4*k*k),
                  ("field free, read later","fixed",0,4*np.pi**2),("field returns, read later","fixed",1,16*np.pi**2)):
    print(f"{lab:28s} {least(r,m):9.4f}  exact {e:9.4f}")
