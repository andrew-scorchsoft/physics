"""Finite states per site, 1+1 d: two different Ising species coupled by g(ss')(tt').
(i) isotropic Euclidean lattice, H=-log T;  (ii) ordinary Hamiltonian with free speeds
set equal, then coupled.  c^2 is read from the exact free lattice dispersion:
 (i) [2cosh E(k)-2cosh E(0)]/(2-2cos k),  (ii) [E(k)^2-E(0)^2]/(2-2cos k).
Both equal 1 exactly at g=0 in infinite volume."""
import numpy as np, sys
from scipy.sparse.linalg import LinearOperator,eigsh
def setup(L):
    n=2*L; I=np.arange(1<<n); z=np.array([1-2*((I>>j)&1) for j in range(n)],dtype=np.int8)
    a,b=z[:L],z[L:]; za=np.zeros(1<<n);zb=za.copy();zz=za.copy()
    for i in range(L):
        u=(a[i]*a[(i+1)%L]).astype(float);v=(b[i]*b[(i+1)%L]).astype(float);za+=u;zb+=v;zz+=u*v
    lo=I&((1<<L)-1);hi=I>>L;r=lambda x:((x<<1)|(x>>(L-1)))&((1<<L)-1)
    return n,za,zb,zz,(r(hi)<<L)|r(lo)
def site(v,L,W):                           # apply 4x4 W (basis 2*tb+ta) on each site
    for i in range(L):
        A=v.reshape(1<<(L-1-i),2,1<<(L-1),2,1<<i)
        v=np.einsum('BAba,xbyaz->xBYAz'.replace('Y','y'),W,A,optimize=True).reshape(-1)
    return v
def levels(op,L,rot,x_w):
    """lowest level for parity (A odd / B odd) and momentum 0,1 ; op acts on vectors"""
    X=np.array([[0,1],[1,0]]);e=np.eye(2)
    flipA=(np.arange(1<<2*L)^((1<<L)-1));flipB=flipA^((1<<2*L)-1)
    out={}
    for name,(pa,pb,k) in dict(vac=(1,1,0),A0=(-1,1,0),A1=(-1,1,1),B0=(1,-1,0),B1=(1,-1,1)).items():
        ph=2*np.pi*k/L
        def proj(v):
            v=.5*(v+pa*v[flipA]);v=.5*(v+pb*v[flipB])
            s=v.copy();w=v
            for j in range(1,L):
                w=w[rot];s=s+np.cos(ph*j)*w
            return s/L*(1 if k==0 else 2)
        f=lambda v:proj(op(proj(v)))
        lo=LinearOperator((1<<2*L,)*2,matvec=lambda v:f(v.reshape(-1)),dtype=float)
        rng=np.random.default_rng(1);out[name]=eigsh(lo,k=1,which='LA',v0=proj(rng.normal(size=1<<2*L)),tol=1e-11,ncv=16)[0][0]
    return out
def iso(L,bA,bB,g):
    n,za,zb,zz,rot=setup(L);V=np.exp(.5*(bA*za+bB*zb+g*zz))
    s=[1,-1];W=np.array([[np.exp(bA*s[a]*s[c]+bB*s[b]*s[d]+g*s[a]*s[b]*s[c]*s[d]) for d in (0,1) for c in (0,1)] for b in (0,1) for a in (0,1)])
    assert np.linalg.eigvalsh(W).min()>0
    W=W.reshape(2,2,2,2)
    l=levels(lambda v:V*site(V*v,L,W),L,rot,None);E={q:np.log(l['vac']/l[q]) for q in l};k=2*np.pi/L
    c=lambda s:(2*np.cosh(E[s+'1'])-2*np.cosh(E[s+'0']))/(2-2*np.cos(k))
    return E['A0'],E['B0'],c('A'),c('B')
def ham(L,lA,lB,g):
    n,za,zb,zz,rot=setup(L);JA,JB=1/(2*lA**.5),1/(2*lB**.5);diag=JA*lA*za+JB*lB*zb+g*zz
    idx=np.arange(1<<2*L)
    def op(v):
        r=diag*v+50*v
        for i in range(L):
            r=r+JA*v[idx^(1<<i)]+JB*v[idx^(1<<(i+L))]
        return r
    l=levels(op,L,rot,None);E={q:l['vac']-l[q] for q in l};k=2*np.pi/L
    c=lambda s:(E[s+'1']**2-E[s+'0']**2)/(2-2*np.cos(k))
    return E['A0'],E['B0'],c('A'),c('B')
print("model  L   g    mA     mB     cA^2    cB^2   cA^2-cB^2")
L,g=9,.05
def show(nm,r): print(f"{nm:4} {L:3} {g:5.2f} {r[0]:.4f} {r[1]:.4f} {r[2]:.5f} {r[3]:.5f} {r[2]-r[3]:+.5f}")
for a,b in ((.30,.18),(.33,.24),(.36,.29)): show("iso",iso(L,a-g*.6,b-g*.6,g))
for a,b in ((.5,.2),(.5,.3),(.65,.4)): show("ham",ham(L,a,b,g))
g=0.
show("iso",iso(L,.33,.24,g)); show("ham",ham(L,.5,.3,g))
