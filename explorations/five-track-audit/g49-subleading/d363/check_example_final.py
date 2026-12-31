"""Independent two-open polarisation and uniform-bound review."""
from itertools import product
from math import exp, sqrt, pi
import numpy as np
import sympy as sp

# Rows and columns follow fermion mode ordering (all of leg 1, then leg 2).
# The grouped single-index basis is ordered by flavour and then by leg.
states=list(product(range(4),repeat=4))
def sign(state):
    labels=[i+4*j for i,n in enumerate(state) for j in (0,1) if n & (1<<j)]
    return (-1)**sum(i>j for k,i in enumerate(labels) for j in labels[k+1:])
v=np.zeros(256)
for A,B in product([{0,1},{2,3}],repeat=2):
    z=tuple((i in A)+2*(i in B) for i in range(4))
    v[states.index(z)]=sign(z)/2
def rep(a):
    d,e=np.cos(a/2),np.sin(a/2)
    w=np.eye(4)
    w[1:3,1:3]=[[d,-e],[e,d]]
    u=np.kron(w,w)
    return np.kron(u,u)
for a in np.linspace(0, np.pi,9):
    U=rep(a)
    assert np.max(abs(U.T@U-np.eye(256)))<1e-13
    assert abs(v@U@v-(3+np.cos(a)**2)/4)<1e-13
    assert np.max(abs(rep(-.3)@rep(a+.3)-U))<1e-13
C,s,V=sp.symbols("C s V",positive=True)
opened=(2*C*s**2)**2/(16*sp.pi)
closed=16*sp.pi*C**2*s**2*sp.pi**3*s**2/(2*(2*sp.pi)**5)
assert sp.cancel(opened-closed)==0
assert sp.cancel((opened+closed)/2*V/(2*s**2)-C**2*V*s**2/(8*sp.pi))==0
assert exp(-8)*3/(40*162*17*9**4)>1e-13
assert 2*20**2*12<1e4 and 64*20**2*1e4*101/pi<1e10
assert 6*exp(10/6)*2**10<5e4 and 4*21*5e4*24*4**4<1e11
assert .5*1.05**2*1.01**3<.57
assert 64e-40*1e35/pi<.00021 and (sqrt(.57)+sqrt(.00021))**2<1
print("Two-open Fock transport, scalar minors, both IR cuts and disk constants passed")
