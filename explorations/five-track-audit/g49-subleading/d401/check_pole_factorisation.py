#!/usr/bin/env python3
"""Clifford factorization, closed-collar analytic and finite-contact checks.

Dyadic Gaussian-integer fixtures give exactly representable complex128 entries,
so equality tests are exact in these finite fixtures (not approximate tolerance).
The written Clifford identities, not the fixtures alone, establish the general
polynomial relations.
"""
import itertools
import math
import numpy as np
import mpmath as mp

X = np.array([[0,1],[1,0]],complex)
Y = np.array([[0,-1j],[1j,0]],complex)
Z = np.diag([1,-1]).astype(complex)
i2 = np.eye(2,dtype=complex)
def prod(xs):
    r=np.array([[1]],complex)
    for x in xs: r=np.kron(r,x)
    return r
G = [prod([Z]*j+[M]+[i2]*(4-j)) for j in range(5) for M in (X,Y)]
I=np.eye(32,dtype=complex)
for a,b in itertools.product(range(10),repeat=2):
    assert np.array_equal(G[a]@G[b]+G[b]@G[a],2*I*(a==b))
chir=prod([Z]*5)
projectors=[(I+chir)/2,(I-chir)/2]
slash=lambda p:sum(x*g for x,g in zip(p,G))

def fixture(p,k,l,m):
    p,k,l,m=map(lambda x:np.pad(np.array(x,complex),(0,10-len(x))),(p,k,l,m))
    s=p@k; a=l@k; q=p+k
    assert p@p==k@k==l@l==m@m==0 and p@l==k@m==1
    P,K,L,M,Q=map(slash,(p,k,l,m,q))
    U=K@M/2
    assert np.array_equal(U@U,U)
    assert np.array_equal(K@U,0*I)
    u=[(g-kk*M)@U for g,kk in zip(G,k)]
    assert np.array_equal(sum(kk*uu for kk,uu in zip(k,u)),0*I)
    assert all(np.array_equal(K@uu,0*I) for uu in u)
    assert np.array_equal(sum(g@uu for g,uu in zip(G,u)),8*U)
    def N(e):
        out=np.zeros_like(I)
        # Contract the sphere YM tensor and the R propagator & disk gamma trace
        for mu,nu in itertools.product(range(10),repeat=2):
            if e[mu,nu]==0: continue
            out+=e[mu,nu]*((P-K)@Q@G[nu]@u[mu] +
                (p+2*k)[mu]*sum(g@Q@G[nu]@uu for g,uu in zip(G,u)) +
                G[mu]@Q@G[nu]@sum(v*uu for v,uu in zip(-2*p-k,u)))
        return out
    e1=np.outer(p,l); e2=np.outer(l,p)
    pdotu=sum(v*uu for v,uu in zip(p,u))
    ldotu=sum(v*uu for v,uu in zip(l,u))
    F1=sum(g@Q@L@uu for g,uu in zip(G,u))-L@pdotu
    F2=(P-K)@ldotu+(1+2*a)*8*U-2*L@pdotu
    assert np.array_equal(N(e1),2*s*F1)
    assert np.array_equal(N(e2),2*s*F2)
    assert np.array_equal(N(e1+e2),2*s*(8*(P@L+(1+4*a)*I)-2*I+s*L@M+a*P@M)@U)
    assert np.array_equal(N(np.eye(10)),2*s*(-8*P@M@U))
    if s:
        assert np.array_equal(N(np.eye(10)-e1-e2)/(16*s),
             (L@P-(4*a+11/4)*I-P@M-(s*L@M+a*P@M)/8)@U)
    else:
        # Complexified on-shell q and independent p,k (not a collinear special case).
        assert np.array_equal(N(np.eye(10)-e1-e2),0*I)
    for chi in projectors:
        assert np.trace(chi@L@P)==16
        assert np.trace(chi@(L@P-P@L))==0
    print("p.k",s,"exact factorization and Weyl trace pass")

fixture([1,1j],[1,0,1j],[.5,-.5j],[.5,0,-.5j])
fixture([1,1j],[2,0,2j],[.5,-.5j],[.25,0,-.25j])
# Change longitudinal reference while retaining null l and p·l=1.
fixture([1,1j],[1,0,1j],[.5,-.5j,1,1j],[.5,0,-.5j])
fixture([1,1j],[1,1j,1,1j],[.5,-.5j],[.5,-.5j])

mp.mp.dps=60
R=lambda y:(1-y)/(1+y)
lo=mp.mpf('0.125'); hi=mp.mpf('0.99')
for s in [mp.mpf('0.25'),mp.mpf('1'),mp.mpf('2')]:
    bulk=s*mp.quad(lambda y:R(y)**s/(1-y*y), [lo,hi])
    # Integrate collar after r substitution; avoids rounding y=1 in quadrature.
    collar=s/2*mp.quad(lambda r:r**(s-1), [0,R(hi)])
    total=R(lo)**s/2
    assert abs(bulk-(R(lo)**s-R(hi)**s)/2)<mp.mpf('1e-55')
    assert abs(bulk+collar-total)<mp.mpf('1e-14') # direct singular quadrature
for s in [mp.mpf('1e-5'),mp.mpf('1e-9')]:
    bulk=(R(lo)**s-R(hi)**s)/2
    collar=R(hi)**s/2
    assert abs(bulk)<3*s and abs(collar-mp.mpf('.5'))<3*s
print("closed collar exact antiderivative, numerical partition and zero-momentum limit pass")
