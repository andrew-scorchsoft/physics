"""Explicit closed flat spin 5-manifold with a Q8 bundle on which Dirac x rho has exactly one complex zero mode.
M5 = mapping torus of x -> -x+c on (Hantzsche-Wendt 3-manifold) x S^1.  Flat metric => D^2 = nabla^* nabla,
so zero modes are parallel, i.e. invariants of pi_1 on S x rho.  Everything is checked on generators and relations."""
import itertools, numpy as np
from fractions import Fraction as F
s0=np.eye(2);sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1])
g=[np.kron(sx,s0),np.kron(sy,sx),np.kron(sy,sy),np.kron(sy,sz)]     # gamma_1..4, x5 has gamma5
G5=g[0]@g[1]@g[2]@g[3]
h=F(1,2)
# affine diagonal elements: (signs in {+-1}^5, translation)
def mul(a,b): return (tuple(x*y for x,y in zip(a[0],b[0])),tuple(t+s*u for t,s,u in zip(a[1],a[0],b[1])))
def inv(a): return (a[0],tuple(-s*t for s,t in zip(*a)))
B=((1,1,-1,-1,1),(0,h,h,0,0)); C=((1,-1,1,-1,1),(0,0,h,h,0))
sols=[]
for c in itertools.product((F(0),h,F(1,4)),repeat=4):
    A=((-1,-1,-1,-1,1),c+(F(1),))
    # lattice Z^5-with x5 period 2 (A^2)
    ident=(1,)*5
    lat=lambda w:w[0]==ident and all(t.denominator==1 for t in w[1])
    # closure: point group Z2^3; all commutators and squares must be lattice translations
    els=[A,B,C]
    if not all(lat(mul(mul(a,b),mul(inv(a),inv(b)))) for a in els for b in els): continue
    # x5: translations are in 2Z only
    ok=True; reps=[]
    for e in itertools.product((0,1),repeat=3):
        w=(ident,(F(0),)*5)
        for x,k in zip(els,e):
            if k: w=mul(w,x)
        reps.append((e,w))
        if any(e):
            # free iff for no lattice shift is there a fixed point: need a + direction with non-integral shift (mod 1; mod 2 for x5)
            if not any(s==1 and ((t%1!=0) if i<4 else (t%2!=0)) for i,(s,t) in enumerate(zip(*w))): ok=False
    if not ok: continue
    # spin lifts: matrices for A,B,C and signs for the 5 lattice generators
    sB=g[2]@g[3]; sC=g[1]@g[3]; sA=G5
    for sg in itertools.product((1,-1),repeat=5):
        eps=lambda t: np.prod([sg[i]**(int(t[i]) if i<4 else int(t[i]//2)) for i in range(5)])
        # presentation: squares, commutators, action on lattice (signs invariant automatically as inversion preserves +-1)
        S=[sA,sB,sC]; good=True
        for i,a in enumerate(els):
            w=mul(a,a)
            if w[1][4]%2: good=False;break
            if not np.allclose(S[i]@S[i],eps(w[1])*np.eye(4)): good=False
            for j,b in enumerate(els):
                w=mul(mul(a,b),mul(inv(a),inv(b)))
                if not np.allclose(S[i]@S[j]@np.linalg.inv(S[i])@np.linalg.inv(S[j]),eps(w[1])*np.eye(4)): good=False
        if good: sols.append((c,sg))
print("number of (c, spin structure) found:",len(sols)); print("example:",sols[0])
# rho = pi_1 on S_+ (G5 eigenvalue +1)
c,sg=sols[0]
w,V=np.linalg.eigh(G5); P=V[:,w>0]; r=lambda m:P.conj().T@m@P
gens=[G5,g[2]@g[3],g[1]@g[3]]; extra=[-np.eye(4)] if -1 in sg else []
grp=[np.eye(2)]
while True:
    new=[a@r(x) for a in grp for x in gens+extra]; n=len(grp)
    for x in new:
        if not any(np.allclose(x,y) for y in grp): grp.append(x)
    if len(grp)==n: break
print("image of rho has order",len(grp),"nonabelian:",not np.allclose(r(gens[1])@r(gens[2]),r(gens[2])@r(gens[1])))
def invdim(mats):
    d=mats[0].shape[0]; M=np.vstack([m-np.eye(d) for m in mats]); return d-np.linalg.matrix_rank(M,tol=1e-9)
# signs of lattice generators cancel between S and rho (same +-1)
print("dim ker D x rho =",invdim([np.kron(m,r(m).conj()) for m in gens]))
T=[np.diag(x) for x in ([-1,-1,-1,-1,1],[1,1,-1,-1,1],[1,-1,1,-1,1])]
print("dim ker D x T5 x rho =",invdim([np.kron(np.kron(m,r(m).conj()),t) for m,t in zip(gens,T)]))
