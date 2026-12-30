"""Attack the other half of 1709.03985's conjecture: look for M2 NOT positive definite but Z_I V>0 everywhere.
Cheap necessary filters first (total charges, 1/r_a coefficients at each centre), then points."""
import numpy as np,sys
from bubbles import setup,fields,points
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); T=float(sys.argv[3]); import time; t0=time.time()
c=dict(all=0,indef=0,charges=0,centres=0,survive=0,pd=0,pdbad=0); worst=1e9; keep=[]
while time.time()-t0<T:
    q=rng.integers(-5,6,n).astype(float); q[-1]=1-q[:-1].sum()
    if (q==0).any(): continue
    l=10**rng.uniform(-1,1,3)
    X=rng.normal(size=(n,3))*10**rng.uniform(-2,1)
    if rng.random()<.5: X*=10**rng.uniform(-1.5,1,(n,1))
    P0=rng.normal(size=n)*10**rng.uniform(-1,1); P1=P0*rng.normal()+rng.normal(size=n)*10**rng.uniform(-1.5,.5)
    try: r,qq,P2,M2=setup(q,X,P0,P1,l)
    except np.linalg.LinAlgError: continue
    c['all']+=1; P=[P0,P1,P2]; D=[p[None]-p[:,None] for p in P]
    ispd=np.linalg.eigvalsh(M2).min()>0; c['pd' if ispd else 'indef']+=1
    W=[-qq*D[(I+1)%3]*D[(I+2)%3] for I in range(3)]
    cen=[(l[I]*q+(W[I]/r).sum(1)) for I in range(3)]
    if ispd:
        if min(x.min() for x in cen)<=0 or min(w.sum() for w in W)<=0: c['pdbad']+=1
        continue
    if min(w.sum() for w in W)<=0: continue
    c['charges']+=1
    if min(x.min() for x in cen)<=0: continue
    c['centres']+=1
    ZV,I4,ra,V=fields(q,X,P,points(X,rng,3000),l)
    rel=(ZV*ra.min(1)).min()
    if rel>-1e-9: c['survive']+=1; keep.append((q,l,X,P0,P1,P2))
print(n,c)
for k in keep[:3]: print(k)
