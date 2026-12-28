"""D=4: how much of the least possible smooth noise comes from the randomness of the links? Same space E as quiet.py.
Splits the link rule into its average (exp(-V)) and the rest. Half trace norm per smooth mode for each. Usage: floor.py N reps seed"""
import sys,numpy as np,scipy.linalg as sl
from webs import *
N,reps,seed=map(int,sys.argv[1:4]); rng=np.random.default_rng(seed); out=[]; qs=[.02,.05,.1,.2,1.]
for r in range(reps):
    p,T=sprinkle(4,N,rng); C,s=order(p); R=rule('link',C,s,4); A=R-R.T; R=rule('mean',C,s,4); B=R-R.T; del R,C,s
    G=p@p.T; g=np.diag(G); K=np.exp(-(g[:,None]+g[None]-2*G)/(4*1.5**2)).astype(np.float32); del G
    l,Q=sl.eigh(K,overwrite_a=True,check_finite=False,driver='evd'); Q=Q[:,::-1]; del K
    A=Q.T@A@Q; B=Q.T@B@Q; row=[(A**2).sum()/N,((A-B)**2).sum()/N]
    for q in qs:
        k=int(q*N); row+=[sl.svdvals(M[:k,:k]).sum()/2/k for M in (A,B,A-B)]
    out.append(row)
a=np.mean(out,0); sd=a[1]**.5
print(f"N={N} T={T:.2f} | "+"  ".join(f"q={q}: links {a[2+3*i]:.4f} average {a[3+3*i]:.4f} random part {a[4+3*i]:.4f} (semicircle guess {4/(3*np.pi)*sd*q**.5:.4f})" for i,q in enumerate(qs)),flush=True)
