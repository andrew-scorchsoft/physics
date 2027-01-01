#!/usr/bin/env python3
"""Checks for D395 IR-UNIFORM; not a full string graph calculation."""
from fractions import Fraction as F
from math import ceil, exp, gamma, log, pi, sqrt
from random import Random
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1
from sympy import Matrix

rng = Random(395)
def analyse(kinds, edges, derivatives=None):
    """edge = (source, target, closed, physical_fermion)."""
    B = sum(k == 'B' for k in kinds)
    C = sum(k == 'C' for k in kinds)
    D = sum(k == 'D' for k in kinds)
    E = len(edges)
    Ec = sum(e[2] for e in edges)
    Eo = E-Ec
    f = sum(e[3] for e in edges)
    # Connected graph assumed. A fixed D point absorbs unconserved momentum.
    M = np.zeros((len(kinds), E), dtype=int)
    weights = [F(0) for _ in kinds]
    for j, (u, v, closed, fermion) in enumerate(edges):
        assert closed or all(kinds[i] != 'C' for i in (u, v))
        M[u,j] += 1
        M[v,j] -= 1
        w = F(4 if closed else 1) + F(int(fermion), 2)
        weights[u] += w
        weights[v] += w
    p_rows = [i for i,k in enumerate(kinds) if k != 'D']
    p = Matrix(M[p_rows,:].tolist()).rank() if p_rows else 0
    c_rows = [i for i,k in enumerate(kinds) if k == 'C']
    c_cols = [i for i,e in enumerate(edges) if e[2]]
    c = Matrix(M[np.ix_(c_rows,c_cols)].tolist()).rank() if c_rows and c_cols else 0
    pure_bulk = C == len(kinds)
    assert p == B+C-(D==0)
    assert c == C-pure_bulk
    L,T = E-p,Ec-c
    if derivatives is None:
        # Saturate the local soft-weight sufficiency condition. This tests the
        # algebra, not whether the indicated vertex arises physically.
        derivatives = [
            max(0,ceil((4 if kind=='B' else 10 if kind=='C' else 0)-w))
            for kind,w in zip(kinds,weights)]
    degree = 4*L+6*T-2*E+f+sum(derivatives)
    expr = sum(w+d-(4 if k=='B' else 10 if k=='C' else 0)
               for k,w,d in zip(kinds,weights,derivatives))
    expr += 4*(D==0)+6*pure_bulk
    assert degree == expr
    return degree, sum(w for k,w in zip(kinds,weights) if k=='D')

# Two repeated open scalar lines, same constrained loop momentum.
edges=[(0,1,False,False),(1,0,False,False)]
assert analyse('DB',edges,[0,2]) == (2,2)
assert analyse('DB',edges,[0,0]) == (0,2)  # genuine failure of missing numerator
# Three repeated propagators separated by two kinetic insertions.
assert analyse('DBB',[(0,1,False,False),(1,2,False,False),(2,0,False,False)],[0,2,2]) == (2,2)
# mixed open and closed continuum
assert analyse('DBC',[(0,1,False,False),(1,2,True,False),(2,0,True,False)],[0,0,2]) == (6,5)

for _ in range(200):
    N=rng.randrange(2,8)
    kinds=[rng.choice('DBC') for _ in range(N)]
    def rand_edge(u,v):
        closed = kinds[u]=='C' or kinds[v]=='C' or rng.random()<.4
        return u,v,closed,rng.random()<.4
    edges=[rand_edge(i,rng.randrange(i)) for i in range(1,N)]
    edges += [rand_edge(rng.randrange(N),rng.randrange(N)) for _ in range(rng.randrange(8))]
    degree, defect=analyse(kinds,edges)
    assert degree >= defect + (0 if 'D' in kinds else 4)
    assert degree>0
print('IR incidence and local-margin checks: 204 fixtures pass')

# Independent radial quadrature against repeated same-momentum analytic result
for m in (1.,.1,.01,.001,1e-5):
    L=.7
    I=(1+L*m)*exp(L*m)*exp1(L*m)-1
    J=1/L+m-(2*m+L*m*m)*exp(L*m)*exp1(L*m)
    a=quad(lambda t:t*exp(-L*t)/(t+m)**2,0,np.inf,epsabs=2e-10)[0]
    b=quad(lambda t:t*t*exp(-L*t)/(t+m)**2,0,np.inf,epsabs=2e-10)[0]
    assert abs(a-I)<2e-8 and abs(b-J)<2e-8
    print('m',m,'16π² I_m',I,'16π² J_m',J)

# Verify the four-dimensional angular mean without assuming the identity.
for K in (.3,1.,2.):
    for t in (.2,.7,1.3,3.7):
        ang=quad(lambda theta: (2/pi)*np.sin(theta)**2 /
                 (t+K*K+2*sqrt(t)*K*np.cos(theta)),0,pi,epsabs=1e-11)[0]
        assert abs(ang-1/max(t,K*K))<1e-9
    x=L*K*K
    theory=-np.expm1(-x)/x+exp1(x)
    numerical=quad(lambda t: exp(-L*t)/max(t,K*K),0,K*K)[0] + quad(
        lambda t:exp(-L*t)/max(t,K*K),K*K,np.inf)[0]
    assert abs(theory-numerical)<1e-10
# The shifted massless kinetic numerator has a genuine K^2 log K^2 jet.
for K in (1.,.2,.03,.004,.0005):
    x=L*K*K
    s0=-np.expm1(-x)/x
    exact=1/(2*L)+s0/(2*L)-K*K/2*(s0+exp1(x))
    def shell(t):
        # Angular average of [p·(p+K)]/[(p+K)^2], then cancel
        # the radial p^2 from measure against the first denominator.
        return exp(-L*t)*.5*(1+(t-K*K)/max(t,K*K))
    numeric=quad(shell,0,K*K,epsabs=1e-11)[0]+quad(shell,K*K,np.inf,epsabs=1e-11)[0]
    assert abs(exact-numeric)<1e-10
    ratio=(exact-1/L)/(K*K)-.5*log(x)
    print('shifted kinetic K²',K*K,'subtracted jet constant',ratio)
    if K<.001:
        assert abs(ratio-(np.euler_gamma/2-.75))<1e-5

print('4D shifted-loop logarithm / kinetic numerator checks pass')

# Full moment: independent quadrature after changing variables Z=UR (Gamma(3)).
for n in (0,1,2):
    for t,s in ((0,0),(3,1),(-1,1),(1,2),(0,2)):
        f_num=quad(lambda z:z**(2+s)*exp(-z),0,np.inf)[0]
        r_num=quad(lambda r:r**(2*n+2+t-s)*exp(-r*r),0,np.inf)[0]
        val=f_num*r_num/gamma(n+1.5)
        exact=gamma(3+s)*gamma(n+1.5+(t-s)/2)/(2*gamma(n+1.5))
        assert abs(val/exact-1)<1e-9
print('SWY moments pass for all three rows')

# Sharp tail law: integrate in unscaled h and x=hr, not the scaled saddle.
# E[q^b r^t h^s e^-h]/q^(b+2n+3); positive double integral.
def tail_ratio(q,n,t,s):
    power=2*n+5+t
    exponent=s-(2*n+4+t)
    assert exponent>-1
    def inner(h):
        # Exp(-u^2) suppresses small h. h=0 has measure zero.
        if h<=1e-15:
            return 0.
        z=q/h
        return h**exponent*exp(-h)*quad(
            lambda x:x**power*exp(-x-(z*x)**2),0,np.inf,epsabs=1e-8)[0]
    val=quad(inner,0,np.inf,epsabs=1e-7)[0]/gamma(n+1.5)
    limit=gamma(power+1)*gamma(exponent+1)/gamma(n+1.5)
    return val,limit
for n,t,s,b in ((0,0,4,-2),(0,1,5,0),(1,0,6,-2),(2,1,9,0)):
    ratios=[]
    for q in (.02,.004,.0008):
        val,lim=tail_ratio(q,n,t,s)
        ratios.append(val/lim)
        print('tail n,t,s,b=',(n,t,s,b),'q',q,'normalized to limit',val/lim)
    assert all(0<r<1 for r in ratios)
    assert ratios[0]<ratios[1]<ratios[2]
    assert ratios[-1]>.94
print('fixed-separation tail powers confirmed (pure R² disk hazard and mixed suppression)')
