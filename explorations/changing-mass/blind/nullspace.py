"""How unique is an exactly unbiased order-only rule?  D=2, two labels, exact for ALL two-valued mu.
Dilation: each n separately.  Condition for zero rules w(P,S): for all theta(z), int dz E_labels~theta w = 0.
Work with 2D orders as permutations (exact rational linear algebra through random theta tests is avoided:
use the level-j conditions; test points z_T random, enough of them to reach full rank).
Two versions: rules on posets, rules on 2D orders with embedding (permutations)."""
import itertools, numpy as np
rng=np.random.default_rng(1)
from math import factorial
def canon(rel,S,n):
    best=None
    for p in itertools.permutations(range(n)):
        key=(tuple(S[i] for i in p),tuple(rel[i][j] for i in p for j in p))
        if best is None or key<best: best=key
    return best
def run(n,embedded):
    idx={};perms=list(itertools.permutations(range(n)))
    def var(perm,S):
        if embedded: k=(perm,S)
        else:
            rel=[[int(i<j and perm[i]<perm[j]) for j in range(n)] for i in range(n)]; k=canon(rel,S,n)
        return idx.setdefault(k,len(idx))
    V={(p,S):var(p,S) for p in perms for S in itertools.product((0,1),repeat=n)}
    N=len(idx); rows=[]
    # condition at level T (j points at fixed z, others uniform): alternating sum over labels on T, others label a
    for j in range(n+1):
        for trial in range(1 if j==0 else 60*(1+j*n)):
            u=rng.random(j);v=rng.random(j); row=np.zeros(N)
            xs=np.concatenate([[0],np.sort(u),[1]]);ys=np.concatenate([[0],np.sort(v),[1]]);gx=np.diff(xs);gy=np.diff(ys)
            # choose cells for the n-j others
            ou=np.argsort(u); ru=np.argsort(np.argsort(u)); rv=np.argsort(np.argsort(v))
            m=n-j
            for cu in itertools.product(range(j+1),repeat=m):
                for cv in itertools.product(range(j+1),repeat=m):
                    w=np.prod(gx[list(cu)])*np.prod(gy[list(cv)]) if m else 1.
                    # orders within a gap uniformly random: enumerate all tie-breaks through permutations of others
                    tb=list(itertools.permutations(range(m)))
                    for t1 in tb:
                        for t2 in tb:
                            pts=[(ru[i]+.0,0,rv[i]+.0,0,1) for i in range(j)]+[(cu[k]-.5,t1[k],cv[k]-.5,t2[k],0) for k in range(m)]
                            pts.sort(key=lambda p:(p[0],p[1])); vs=sorted((p[2],p[3]) for p in pts)
                            perm=tuple(vs.index((p[2],p[3])) for p in pts); marks=[i for i,p in enumerate(pts) if p[4]]
                            for bits in itertools.product((0,1),repeat=j):
                                S=[0]*n
                                for i,bb in zip(marks,bits): S[i]=bb
                                row[V[(perm,tuple(S))]]+=w/len(tb)**2*(-1)**(j-sum(bits))
            rows.append(row)
            if len(rows)>3*N+50 and trial>40: break
    A=np.array(rows); s=np.linalg.svd(A,compute_uv=False); rank=int((s>1e-9*s[0]).sum())
    print(f"n={n} {'embedded 2D orders' if embedded else 'posets'}: unknowns {N}, independent conditions {rank}, freedom {N-rank}; gap in singular values {s[rank-1]:.2e} -> {s[rank] if rank<len(s) else 0:.1e}",flush=True)
for n in (1,2,3): run(n,False); run(n,True)
