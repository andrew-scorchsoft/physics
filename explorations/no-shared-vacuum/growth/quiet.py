"""How quiet can ANY state make the smooth part of the field? E = the smoothest fraction q of functions on the points
(top eigenvectors of a Gaussian kernel of width 1.5). For every state, the average of W over E is at least tr|P A P|/(2 dim E),
and some state on the whole algebra comes as close as you like. 'sj' is what the Sorkin-Johnston state gives on E.
Usage: quiet.py D rule web N reps seed"""
import sys,numpy as np,scipy.linalg as sl
from webs import *
D,name,web,N,reps,seed=int(sys.argv[1]),sys.argv[2],sys.argv[3],*map(int,sys.argv[4:7])
rng=np.random.default_rng(seed); out=[]; qs=[.02,.05,.1,.2,1.]
for r in range(reps):
    p,T=(sprinkle if web=='random' else lattice)(D,N,rng); C,s=order(p); R=rule(name,C,s,D); Del=R-R.T; del R,C,s
    G=p@p.T; g=np.diag(G); K=np.exp(-(g[:,None]+g[None]-2*G)/(4*1.5**2)).astype(np.float32); del G
    l,Q=sl.eigh(K,overwrite_a=True,check_finite=False,driver='evd'); Q=Q[:,::-1]; del K
    lam,V=sj(Del); row=[]
    M=Q.T@V
    for q in qs:
        k=int(q*len(p)); B=Q[:,:k].T@Del@Q[:,:k]
        row+=[sl.svdvals(B).sum()/(2*k),((M[:k]**2)@lam).sum()/k]
    out.append(row)
a=np.mean(out,0)
print(f"D={D} {name} {web} N={len(p)} T={T:.2f} | "+"  ".join(f"q={q}: least {a[2*i]:.4f} sj {a[2*i+1]:.4f}" for i,q in enumerate(qs)),flush=True)
