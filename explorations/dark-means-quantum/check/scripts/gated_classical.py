"""If 'reads the incoming state only' counts as causal, ANY map does. Example: a gated classical law.
Each species is a 3-level system: 0 = absent, L, R (present, in one of two places).
Pull: the energy term h Z1 Z2 (needs both present). Kicks: Z1*Pi and Z2*Pi, Pi = both present.
Dark on the vacuum and on every state where a species is absent. Same pull. Entangles only if kicks are too weak.
"""
import numpy as np
Z=np.diag([0,1,-1.]);n=np.diag([0,1,1.]);I=np.eye(3)
ZZ=np.kron(Z,Z);K1=np.kron(Z,n);K2=np.kron(n,Z)
def L(r,h,g):
    o=-1j*h*(ZZ@r-r@ZZ)
    for K in (K1,K2): o=o+g*(K@r@K-.5*(K@K@r+r@K@K))
    return o
def pt(r): return r.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9)
rng=np.random.default_rng(1)
plus=np.array([0,1,1])/2**.5
for g in (0,0.5,1.0):
    eps=1e-4; r=np.outer(np.kron(plus,plus),np.kron(plus,plus)).astype(complex)
    out=r+eps*L(r,1.0,g)
    neg=min(np.linalg.eigvalsh(pt(out)))/eps
    # worst over random product inputs
    w=0
    for _ in range(4000):
        a=rng.normal(size=3)+1j*rng.normal(size=3);b=rng.normal(size=3)+1j*rng.normal(size=3);a[0]=b[0]=0  # definite particle numbers
        a/=np.linalg.norm(a);b/=np.linalg.norm(b);v=np.kron(a,b);r2=np.outer(v,v.conj())
        w=min(w,min(np.linalg.eigvalsh(pt(r2+eps*L(r2,1.0,g))))/eps)
    dark=max(np.abs(L(np.outer(v,v.conj()),1.0,g)).max() for v in [np.kron([1,0,0],x) for x in np.eye(3)]+[np.kron(plus,[1,0,0]),np.kron([1,1,1],[1,0,0])])
    X1=np.kron(np.array([[0,0,0],[0,0,-1j],[0,1j,0]]),I); s=np.kron(plus,[0,1,0]); rr=np.outer(s,s).astype(complex)
    print(f"kick rate {g}: change on states with a species missing {dark:.1e}, pull on 1 {np.trace(X1@L(rr,1.0,g)).real:+.3f}, lowest PT eigenvalue/eps {neg:+.4f}, worst of 4000 {w:+.4f}")
