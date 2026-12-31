#!/usr/bin/env python3
"""Exact operational discrimination toy checks, not a real string experiment budget."""
import numpy as np
import sympy as sp
import math
from scipy.stats import binom
from scipy.optimize import linprog

# Angular filter for dimensionless normalised 2+2- helicity amplitude.
x,a=sp.symbols('x a', real=True,positive=True)
w=(3*(x/a)**2-1)/2
p=(3+x*x)/2
assert sp.integrate(w,(x,-a,a))==0
assert sp.simplify(sp.integrate(w*p,(x,-a,a))/(2*a)-a*a/15)==0
print('bounded restricted angular projection: a²/15')

# Exact one/two/three-copy finite phase hypotheses; verify both coherent and product bounds.
def trace_dist(u,v):
    return np.linalg.norm(np.outer(u,u.conj())-np.outer(v,v.conj()),ord='nuc')/2
for dlt in [.12,.3,1.0]:
    for n in [1,2,3,4]:
        a0=np.ones(2**n)/np.sqrt(2**n)
        phase=np.array([math.exp(0)*np.exp(1j*(2*k.bit_count()-n)*dlt/2) for k in range(2**n)])
        d=trace_dist(a0,a0*phase)
        expected=np.sqrt(1-np.cos(dlt/2)**(2*n))
        assert abs(d-expected)<1e-12
        if n*dlt<=np.pi:
            ghz=np.zeros(2**n);ghz[0]=ghz[-1]=1/np.sqrt(2)
            c=trace_dist(ghz,ghz*phase)
            assert abs(c-np.sin(n*dlt/2))<1e-12
        else:
            # eigenvalue convex hull reaches zero, linear programme gives weights
            A=np.stack([np.ones_like(phase.real),phase.real,phase.imag])
            sol=linprog(np.zeros(len(phase)),A_eq=A,b_eq=[1,0,0],bounds=(0,None),method='highs')
            assert sol.success and np.linalg.norm(A@sol.x-[1,0,0])<1e-10
            c=trace_dist(np.sqrt(sol.x),np.sqrt(sol.x)*phase)
            assert abs(c-1)<1e-10
print('finite-dimensional coherent/independent phase channel checks pass')

# A two-outcome Ramsey measurement: phase hypotheses centred at ±dlt/2
# Binomial majority with random tie. Error ≤exp[−N sin²(dlt/2)/2].
for dlt in [.1,.3,1.]:
    t=np.sin(dlt/2); p=(1+t)/2
    for N in [11,50,100,501]:
        cut=(N-1)//2
        err=binom.cdf(cut,N,p)+(binom.pmf(N//2,N,p)/2 if N%2==0 else 0)
        assert err<=np.exp(-N*t*t/2)+1e-12
print('binomial majority protocol check passes')

# Query weighted cap: exact toy log counts at illustrative ε,C=1, ξ=.1, r=.5
# Δ=2 ξ^8 g^(2+r)e^(−2π/g); no physical packet/interaction prefactor implied.
d=.98; xi=.1;r=.5
for g in [.2,.1,.05,.01]:
    logdelta=math.log(2)+8*math.log(xi)+(2+r)*math.log(g)-2*math.pi/g
    logNcoh=math.log(2*math.asin(d))-logdelta
    logNprod=math.log(-4*math.log1p(-d*d))-2*logdelta
    print('toy g=',g,'log10(coherent queries)≈',logNcoh/math.log(10),'log10(independent queries)≈',logNprod/math.log(10))

# Block Ramsey dephasing: two equatorial mixed states phases separated by BΔ.
for gamma in [.02,.1,.5,1.]:
    for B in [1,2,5,10,25,50]:
        dlt=.03; v=np.exp(-gamma*B)
        dm=lambda ph: np.array([[1,v*np.exp(-1j*ph)],[v*np.exp(1j*ph),1]])/2
        rho=dm(-B*dlt/2);sig=dm(B*dlt/2)
        tr=np.linalg.norm(rho-sig,ord='nuc')/2
        assert abs(tr-v*abs(np.sin(B*dlt/2)))<1e-12
        F2=np.trace(rho@sig).real+2*np.sqrt(np.linalg.det(rho).real*np.linalg.det(sig).real)
        assert abs(F2-(1-v*v*np.sin(B*dlt/2)**2))<1e-12
        for M in [1,5,100]:
            N=M*B
            bound=dlt*np.sqrt(N/(8*math.e*gamma))
            assert np.sqrt(max(0,1-F2**M))<bound+1e-11
print('finite-coherence Ramsey block inequality checks pass')
# SWY absolute coupling at fixed string units; fixing Planck units crosses cutoff.
g,ls,xi,eta=sp.symbols('g ls xi eta',positive=True)
Ms=1/ls; Mpl=g**(-sp.Rational(1,4))*Ms
assert sp.simplify((xi*Ms/Mpl)**8-xi**8*g**2)==0
assert sp.simplify(eta*Mpl/Ms-eta*g**(-sp.Rational(1,4)))==0
print('fixed string-energy versus fixed Planck-energy weak-coupling shape check passes')
