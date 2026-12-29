"""Follow-up question. Which graphs G on the sites allow such families? Compute, for the hopping chain,
v_G = max over pairs and times of d_G(x,y)/t at the signal front (amplitude > eps), for growing N.
Family wrt G (built on the true chain) exists whenever d_G <= K d_chain, so allowed graphs are many."""
import numpy as np
from common import *
from scipy.sparse.csgraph import shortest_path
def graph(kind,N,rng):
    A=np.zeros((N,N))
    for i in range(N-1): A[i,i+1]=1
    if kind=="chain+NNN":
        for i in range(N-2): A[i,i+2]=1
    if kind=="chain+30 random edges":
        for _ in range(30): i,j=rng.integers(0,N,2); A[min(i,j),max(i,j)]=1 if i!=j else 0
    if kind=="swap pairs (0 2 1 3 4 6 5 7..)":
        p=np.arange(N); 
        for i in range(1,N-1,4): p[i],p[i+1]=p[i+1],p[i]
        A[:]=0
        for a,b in zip(p[:-1],p[1:]): A[min(a,b),max(a,b)]=1
    if kind=="random permutation chain":
        p=rng.permutation(N); A[:]=0
        for a,b in zip(p[:-1],p[1:]): A[min(a,b),max(a,b)]=1
    if kind=="complete": A=np.triu(np.ones((N,N)),1)
    return shortest_path(A,directed=False,unweighted=True)
for kind in ("chain","chain+NNN","chain+30 random edges","swap pairs (0 2 1 3 4 6 5 7..)","random permutation chain","complete"):
    r=[]
    for N in (100,200,400):
        rng=np.random.default_rng(5); d=graph(kind,N,rng); w,V=np.linalg.eigh(hop(N)); K=0; t=N/4
        P=abs((V*np.exp(-1j*w*t))@V.T); r.append(round(d[P>1e-3].max()/t,2))
    print("%-34s front speed in d_G for N=100,200,400:"%kind,r)
print("same, fixed time t=5: largest d_G/t with amplitude above 1e-3 (must stay bounded as N grows)")
for kind in ("chain","chain+NNN","chain+30 random edges","swap pairs (0 2 1 3 4 6 5 7..)","random permutation chain","complete"):
    r=[]
    for N in (100,200,400):
        rng=np.random.default_rng(5); d=graph(kind,N,rng); w,V=np.linalg.eigh(hop(N))
        P=abs((V*np.exp(-5j*w))@V.T); r.append(round(float(d[P>1e-3].max()/5),2))
    print("%-34s"%kind,r)
