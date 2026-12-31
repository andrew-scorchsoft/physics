#!/usr/bin/env python3
"""Known median/L1 dual optimum applied to bounded angular score (exact integrals + LP check)."""
import sympy as s
from scipy.optimize import linprog
import numpy as np
t,a=s.symbols('t a',real=True,positive=True)
G=(3+a*a*t*t)/2; m=(3+a*a/4)/2
av=lambda f:s.integrate(f,(t,0,1))  # even uniform [-a,a], scaled by |z|/a
P2=(3*t*t-1)/2
th=lambda f:s.integrate(-f,(t,0,s.Rational(1,2)))+s.integrate(f,(t,s.Rational(1,2),1))
assert th(1)==0
assert s.simplify(th(G)-a*a/8)==0
assert s.simplify(s.integrate(m-G,(t,0,s.Rational(1,2)))+s.integrate(G-m,(t,s.Rational(1,2),1))-a*a/8)==0
assert av(P2)==0 and av(P2*P2)==s.Rational(1,5)
assert av(P2*G)==a*a/15
assert s.simplify(av(P2*G)/s.sqrt(av(P2*P2))-a*a/(3*s.sqrt(5)))==0
assert s.simplify((G.subs(t,1)-G.subs(t,0))/2-a*a/4)==0
# Numerical LP on a uniform discrete midpoint grid, even N (median at 1/2).
for aval in [.2,.7,.95]:
    for N in [10,20,100,500]:
        z=(-1+(2*np.arange(N)+1)/N)*aval
        target=(3+z*z)/2
        opt=linprog(-target/N,A_eq=np.ones((1,N))/N,b_eq=[0.],bounds=(-1,1),method='highs')
        assert opt.success
        # for N divisible by 4, signed median midpoint grid integrates this quadratic difference exactly
        assert abs(-opt.fun-aval**2/8) < max(1e-12,aval**2/N**2)
print('uniform median contrast a²/8, polynomial a²/15, free two-point contrast a²/4, homoscedastic proxy a²/(3√5); all checks pass')
