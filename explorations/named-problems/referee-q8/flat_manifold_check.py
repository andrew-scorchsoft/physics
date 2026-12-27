"""Exact + numerical check of the closed flat spin 5-manifold M = R^5/Gamma with a Q8 bundle.
Coordinates (x1,x2,x3,theta,s).  Generators:
 a: (x1+1/2, -x2+1/2, -x3, th, s)   b: (-x1, x2+1/2, -x3+1/2, th, s)   (Hantzsche-Wendt group)
 T: th+1                            t: (-x1,-x2,-x3,-th, s+1)
Q8 bundle phi: a->i, b->j, T->1, t->1.  chi: t->-1, others +1.
Spin lift S = phi (+) phi*chi in SU(2)xSU(2) = Spin(4) in Spin(5)."""
import numpy as np, itertools
from fractions import Fraction as F
h=F(1,2)
def mul(g,k):  # (R,v): x->Rx+v, R diagonal signs
    return (tuple(p*q for p,q in zip(g[0],k[0])), tuple(p*w+v for p,w,v in zip(g[0],k[1],g[1])))
a=((1,-1,-1,1,1),(h,h,F(0),F(0),F(0)))
b=((-1,1,-1,1,1),(F(0),h,h,F(0),F(0)))
t=((-1,-1,-1,-1,1),(F(0),)*4+(F(1),))
e=((1,)*5,(F(0),)*5)
q1=np.eye(2,dtype=complex); qi=np.array([[1j,0],[0,-1j]]); qj=np.array([[0,1],[-1,0]],dtype=complex); qk=qi@qj
reps={}
for al,be,ga in itertools.product((0,1),repeat=3):
    g,ph=e,q1
    if al: g,ph=mul(g,a),ph@qi
    if be: g,ph=mul(g,b),ph@qj
    if ga: g=mul(g,t)
    reps[g[0]]=(g,ph,(-1)**ga)
assert len(reps)==8
# translation subgroup Lambda = Z^4 x 2Z ; phi(T_v)=(-1)^(v1+v2+v3)
def phi_tr(v):
    assert all(c.denominator==1 for c in v) and v[4]%2==0, v
    return (-1)**int(v[0]+v[1]+v[2])
for (g,p,c),(k,q,d) in itertools.product(reps.values(),repeat=2):
    m=mul(g,k); r,pr,cr=reps[m[0]]
    lam=tuple(x-y for x,y in zip(m[1],r[1]))
    assert np.allclose(p@q, phi_tr(lam)*pr) and c*d==cr
print("closure, lattice Z^4 x 2Z, phi and chi are homomorphisms: OK (all 64 products)")
for R,(g,p,c) in reps.items():
    if R==e[0]: continue
    L=(1,1,1,1,2)
    assert any(R[m]==1 and (g[1][m]/L[m]).denominator!=1 for m in range(5)), g
    assert np.prod(R)==1
print("every element with non-trivial holonomy acts without fixed points; orientable: OK")
# quaternion action q -> phi(g) q (chi phi(g))^{-1} must be the rotation part. basis (i,j,k,1)
B=[qi,qj,qk,q1]
for R,(g,p,c) in reps.items():
    for m in range(4):
        assert np.allclose(p@B[m]@np.linalg.inv(c*p), R[m]*B[m])
print("S=(phi, chi phi) covers the holonomy: spin structure OK")
Z=np.zeros((2,2)); 
Srep={R:np.block([[p,Z],[Z,c*p]]) for R,(g,p,c) in reps.items()}
P=sum(np.kron(Srep[R],reps[R][1]) for R in reps)/8
print("dim of parallel sections of S x rho =",round(np.trace(P).real,12))
P0=sum(np.kron(Srep[R],q1) for R in reps)  # trivial Q8 bundle: lattice acts by -1 so no parallel spinors
# ---- numerics: Galerkin Dirac operator with random SU(2) gauge field perturbation -----
gam=[np.block([[Z,B[m]],[B[m].conj().T,Z]]) for m in range(4)]+[np.block([[q1,Z],[Z,-q1]])]
for m in range(5):
    for n in range(5):
        assert np.allclose(gam[m]@gam[n]+gam[n]@gam[m],2*(m==n)*np.eye(4))
    for R in reps: # S(g) gamma_m S(g)^-1 = R_m gamma_m
        S=Srep[R]; assert np.allclose(S@gam[m]@np.linalg.inv(S),R[m]*gam[m])
modes=list(itertools.product((-1,0,1),repeat=5)); idx={n:i for i,n in enumerate(modes)}
N=len(modes); per=np.array([1,1,1,1,2.]); 
def spectrum(eps,seed,twist=True,smear=None):
    rng=np.random.default_rng(seed)
    U={R:np.kron(Srep[R],reps[R][1]) for R in reps}
    # (g.psi)(x)=U(g) psi(g^-1 x); mode e^{2pi i k.x}->U e^{2pi i k.R^-1(x-v)}: k->Rk, phase e^{-2pi i (Rk).v}
    Pj=np.zeros((8*N,8*N),complex)
    for R,(g,p,c) in reps.items():
        v=np.array([float(z) for z in g[1]])
        for n,i in idx.items():
            n2=tuple(r*z for r,z in zip(R,n)); k2=np.array(n2)/per
            Pj[8*idx[n2]:8*idx[n2]+8,8*i:8*i+8]+=U[R]*np.exp(-2j*np.pi*k2@v)/8
    D=np.zeros((8*N,8*N),complex)
    for n,i in idx.items():
        D[8*i:8*i+8,8*i:8*i+8]=np.kron(sum(2*np.pi*n[m]/per[m]*gam[m] for m in range(5)),q1)
    if eps:
        tau=[-1j*qi,-1j*qj,-1j*qk]
        Vk={}
        for d in itertools.product((-1,0,1),repeat=5):
            Vk[d]=rng.normal(size=(5,3))+1j*rng.normal(size=(5,3))
        Vk={d:(Vk[d]+Vk[tuple(-z for z in d)].conj())/2 for d in Vk}
        V=np.zeros_like(D)
        for d,A in Vk.items():
            M=sum(A[m,c]*np.kron(gam[m],tau[c]) for m in range(5) for c in range(3))
            for n,i in idx.items():
                n2=tuple(x+y for x,y in zip(n,d))
                if n2 in idx: V[8*idx[n2]:8*idx[n2]+8,8*i:8*i+8]+=M
        # average V over the holonomy (gauge field equivariant)
        W=np.zeros_like(V)
        for R,(g,p,c) in reps.items():
            v=np.array([float(z) for z in g[1]]); G=np.zeros_like(D)
            for n,i in idx.items():
                n2=tuple(r*z for r,z in zip(R,n)); k2=np.array(n2)/per
                G[8*idx[n2]:8*idx[n2]+8,8*i:8*i+8]=U[R]*np.exp(-2j*np.pi*k2@v)
            W+=G@V@G.conj().T/8
        D=D+eps*W
    assert np.allclose(Pj@Pj,Pj) and np.allclose(D@Pj,Pj@D) and np.allclose(D,D.conj().T)
    w,vec=np.linalg.eigh(Pj); Q=vec[:,w>.5]
    ev=np.linalg.eigvalsh(Q.conj().T@D@Q)
    return ev
for eps,seed in ((0,0),(.05,1),(.3,2),(1.,3)):
    ev=spectrum(eps,seed); o=np.sort(abs(ev))
    print(f"eps={eps}: dim(invariant space)={len(ev)}, #|ev|<1e-9: {(o<1e-9).sum()}, next |ev| {o[1]:.4f} {o[2]:.4f}, spectrum symmetric: {np.allclose(ev,-ev[::-1])}")
