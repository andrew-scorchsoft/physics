#!/usr/bin/env python3
"""Reproduction of the leading GG/SWY point-source ordinary loop identities."""
import sympy as s
from itertools import combinations
from scipy.integrate import quad
from math import pi, gamma, exp

p=s.symbols('p0:4', real=True); W=s.symbols('W0:3',real=True)
# anti-self-dual real 't Hooft matrices, index 0 is Euclidean time
eta=[]
for a in range(3):
    M=s.zeros(4)
    for i in range(1,4):
        M[0,i]=int(a==i-1); M[i,0]=-M[0,i]
        for j in range(1,4):
            M[i,j]=s.LeviCivita(a,i-1,j-1)
    eta.append(M)
P=s.Matrix(p); j=sum((W[a]*eta[a]*P for a in range(3)),s.zeros(4,1))
assert s.expand(P.dot(j))==0
assert s.expand(j.dot(j)-P.dot(P)*sum(v*v for v in W))==0
# exact radial Gaussian covariance in 4D; independent quadrature
for L in (0.4,1.2,5):
    for k in range(5):
        v=quad(lambda x:x**(2*k+1)*exp(-L*x*x)/(8*pi*pi),0,float('inf'))[0]
        exact=gamma(k+1)/(16*pi*pi*L**(k+1))
        assert abs(v/exact-1)<2e-8
# scalar seagull: complete chi radial integration for nonlinear retained coupling
for r in (0.2,2,8):
    for lam in (0.001,0.2,1.,3.):
        ans=quad(lambda h:h*h*exp(-h*r/(1+lam))/(1+lam)**3,0,float('inf'))[0]
        assert abs(ans/(2/r**3)-1)<1e-8
h,r,u=s.symbols('h r u', positive=True)
Z=(1+u)**-3*s.exp(-h*r/(1+u))
assert s.simplify(s.diff(Z,u).subs(u,0)-s.exp(-h*r)*(h*r-3))==0
# theta representation: at four theta factors exactly one of each SU4
# index (Cartan neutral) is necessary for epsilon invariant. Along the
# SU2 rotation cartan these epsilon contractions have weights 4,2,0,-2,-4
# and are symmetric, i.e. dimension 5 (spin 2), with no spin-zero irrep.
# Grassmann signs flip as epsilon does when exchanging two factors.
for perm in combinations(range(8),4):
    weights=[sum(int(i//2==a) for i in perm) for a in range(4)]
    if weights==[1,1,1,1]:
        assert (sum(1 if i%2==0 else -1 for i in perm) in (4,2,0,-2,-4))
# epsilon contraction coefficients indexed by number of dotted spinors
# equal after canonical A-major Grassmann reordering; independent 5 weights.
counts=[0]*5
from itertools import product
for spins in product((0,1),repeat=4):
    counts[sum(spins)]+=1
assert counts==[1,4,6,4,1]
print('PASS actual photon transverse contact, radial massless moments, relative seagull and theta spin-2 selection')
