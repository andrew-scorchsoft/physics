#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb, exp
import numpy as np
from scipy.special import ellipk, ellipe, gamma
from scipy.integrate import quad
c=lambda n:F(comb(2*n,n),4**n)
d=lambda m:2*m*c(m)
for m in range(1,15):
    x=F(1)
    for i in range(m-1):x*=F(3+2*i,2*(i+1))
    assert x==d(m)
omega=lambda n:sum((m*c(m)**2*c(n-m)**2 for m in range(1,n+1)),F(0))
assert [omega(n) for n in range(1,4)]==[F(1,4),F(11,32),F(51,128)]
I=np.eye(2,dtype=complex)
s=[I,1j*np.array([[0,1],[1,0]]),1j*np.array([[0,-1j],[1j,0]]),1j*np.diag([1,-1])]
for v in (np.array([1,0]),np.array([1,1j])/np.sqrt(2),np.array([1,2])/np.sqrt(5)):
    T=np.zeros((10,10,2),dtype=complex)
    for a in range(4):
        for b in range(4):T[a,b]=s[a].conj().T@s[b]@v
    assert abs(np.sum(abs(T)**2)-16)<1e-12
    sym=(T+T.transpose(1,0,2))/2
    st=sym-np.eye(10)[:,:,None]*np.trace(sym,axis1=0,axis2=1)/10
    assert abs(np.sum(abs(st)**2)/64-3/80)<1e-12
for L in (0.4,1.,2.5):
    z=exp(-L)
    A=( (2*ellipk(z)/np.pi)**2 -1)/2
    series=sum(float(omega(n))/n*z**n for n in range(1,180))
    assert abs(A-series)<1e-12
    # independent numerical quadrature of the positive length trace
    def trace(l):
        q=exp(-l)
        if q<1e-10:return q/4
        k=ellipk(q); e=ellipe(q)
        return 4/np.pi**2*k*(e/(2*(1-q))-k/2)
    assert abs(quad(trace,L,40,epsabs=1e-11)[0]-A)<1e-9
    print(f'L={L:g}: partial A={A:.12f}')
# Affine radius factors become an exact length shift.
for rho in (.2,.6):
    for N in range(1,8):
        assert abs(rho**(2*N)*exp(-N)-exp(-(1-2*np.log(rho))*N))<1e-14
s0,s1=.3,1.7
for h in (.0001,.01,.4,2.):
    val=quad(lambda x:exp(-h*x),s0,s1)[0]
    assert abs(val-(exp(-s0*h)-exp(-s1*h))/h)<1e-10
    assert abs(val-(s1-s0))<=h*(s1*s1-s0*s0)/2
for n in range(3):
    er=quad(lambda r:r**(2*n+3)*exp(-r*r),0,np.inf)[0]/quad(lambda r:r**(2*n+2)*exp(-r*r),0,np.inf)[0]
    assert abs(er/(gamma(n+2)/gamma(n+1.5))-1)<1e-10
print('PASS massive weighted matter slice, local affine radius scaling, finite collar and row invariance')
