"""Numerical algebra checks for D446 rank-one uniform cutoff estimates.
Not a Monte Carlo evaluation or a string source calculation.
"""
import numpy as np
from math import pi
rng = np.random.default_rng(446)
max_ratio = np.zeros(3)
for N in [1, 4, 16, 64, 1024]:
    n = np.arange(-N,N+1)
    for _ in range(80):
        s=10**rng.uniform(-4,0)
        R=10**rng.uniform(-2,5)
        phi=rng.uniform(-pi,pi)
        q=np.sqrt(R*R+((2*pi*n+phi)/s)**2)
        q0=q[N]
        if q0<1: continue
        S=[]
        for j,p in enumerate([2,3,4]):
            Sp=np.sum(q**(-p))
            max_ratio[j]=max(max_ratio[j],Sp*q0**p/(1+s*q0))
            assert Sp <= 8*q0**(-p)*(1+s*q0)
            S.append(Sp)
        assert (S[0]*S[1])**4 <= 8**8*2**8*q0**(-12)
print('uniform finite sums p=2,3,4: maxima',max_ratio)

# Exact projection of multiplication by 2 R Y + Y^2; never project Y^2 early.
for N in [2,5,11]:
    n=np.arange(-N,N+1)
    for _ in range(30):
        s=10**rng.uniform(-3,0)
        R=10**rng.uniform(-1,3)
        phi=rng.uniform(-pi,pi)
        q=np.sqrt(R*R+((2*pi*n+phi)/s)**2)
        q0=q[N]
        coeff=np.zeros(2*N+1,dtype=complex)
        z=rng.normal(size=N)+1j*rng.normal(size=N)
        z*=q0/(8*np.sum(np.abs(z)))
        coeff[N+1:]=z;coeff[:N]=np.conj(z[::-1])
        V=np.convolve(coeff,coeff)
        V[N:3*N+1]+=2*R*coeff
        T=V[(n[:,None]-n[None,:])+2*N]
        B=T/q[:,None]/q[None,:]
        assert np.max(np.abs(B-B.conj().T))<1e-9
        eig=np.linalg.eigvalsh(B)
        assert eig.min()>-.5-1e-10
        trB=np.trace(B).real
        assert abs(trB-np.sum(q**-2)*V[2*N].real)<1e-8
        assert trB>=-1e-9
        hs2=np.linalg.norm(B,'fro')**2
        assert -np.log1p(eig).sum() <= -trB+2*hs2+1e-8
        # Cov(w) <= 2 K^-1; relative boost trace <= 2 S3 (one complex component).
        A=np.diag(q*q)+T
        cov=np.linalg.inv(A)
        S3=np.sum(q**-3)
        assert np.trace(cov @ np.diag(1/q)).real <= 2*S3+1e-8
print('passed multiplication determinant, mean-zero trace, and boosted covariance checks')
