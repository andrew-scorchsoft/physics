"""Independent exact/numeric checks of the mixed BPS scalar mass benchmark.
Not a computation of an actual D3 four-photon amplitude.
"""
import math
import itertools
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import erfcx

# Projector algebra in Cliff(1,5), embedded with multiplicity 4 in 32 spinors.
I = sp.eye(2)
X = sp.Matrix([[0,1],[1,0]])
Y = sp.Matrix([[0,-sp.I],[sp.I,0]])
Z = sp.diag(1,-1)
g = []
for j in range(3):
    for M in (X, Y):
        g.append(sp.kronecker_product(*([Z]*j + [M] + [I]*(2-j))))
g[0] *= sp.I
E=sp.eye(8)
zero=sp.zeros(8)
for i,j in itertools.product(range(6),repeat=2):
    assert g[i]*g[j]+g[j]*g[i] == (2*(-1 if i==0 else 1)*E if i==j else zero)
A=g[0]*g[1]*g[2]*g[3]*g[4]*g[5]
B=g[0]*g[4]*g[5]
P=(g[0]*(sp.Rational(3,5)*g[4]+sp.Rational(4,5)*g[5])).applyfunc(sp.simplify)
C=sp.Rational(3,5)*A+sp.Rational(4,5)*B
for M in (A,B,P,C):
    assert (M*M-E).applyfunc(sp.simplify)==zero and M.trace()==0
assert A*B+B*A==zero
for M in (A,B,C):
    assert (M*P-P*M).applyfunc(sp.simplify)==zero
    assert sp.simplify(4*((E+M)*(E+P)/4).trace())==8
assert sp.Matrix.vstack(A-E,B-E).rank()==8
assert sp.Matrix.vstack(A-E,C-E).rank()==8
print("Exact Clifford checks pass: no common neutral M5/M2; each tilted M5/M2 and wave preserves 8 of 32.")

def ratio(b,y,k):
    if b==0:
        return 1.
    val,err=quad(lambda t: math.exp(-2*math.pi*k*t)*math.atan(math.sqrt(2*t+t*t/y)/b),0,np.inf,epsabs=1e-12,epsrel=1e-11)
    return 4*k*val

# Direct nonzero Fourier integral of F_c - F_0 (which decays at infinity).
for y,c,k in itertools.product((.35,.8,1.2),(.1,.6,1.5),(1,2)):
    lam=2*np.pi*k
    direct=4*quad(lambda u: math.log1p(c/math.hypot(u,y)),0,np.inf,weight='cos',wvar=lam,epsabs=1e-12,limlst=200)[0]
    predicted=math.exp(-lam*y)*(1-ratio(c/math.sqrt(y),y,k))/k
    assert abs(direct-predicted)<1e-10+1e-8*abs(direct),(direct,predicted,y,c,k)
print("18 direct oscillatory Fourier transforms of difference agree with exact formula.")

for b,y,k in itertools.product((0.,.01,.3,2.,25.),(1.,10.,100.),(1,2,4)):
    r=ratio(b,y,k); r0=erfcx(b*np.sqrt(np.pi*k))
    assert 1-1e-10<=r/r0<=1+3/(16*np.pi*k*y)+1e-10
print("45 checks of uniform relative bound pass.")

beta=.2;k=1
for y in (100,1e4,1e6):
    print(f"Joint b=beta/sqrt(y), y={y:g}, sqrt(y)*(1-R)={np.sqrt(y)*(1-ratio(beta/np.sqrt(y),y,k)):.9f}; limit {2*beta*np.sqrt(k):.9f}")
assert abs(np.sqrt(1e6)*(1-ratio(beta/1000,1e6,k))-2*beta*np.sqrt(k))<.001
