"""Projected two-scale kernel and noncommuting cap tests."""
import sympy as s
from math import factorial
from itertools import permutations
import numpy as np
from scipy.linalg import expm, norm
from scipy.integrate import quad_vec
x,z=s.symbols('x z',positive=True)
p=[s.Rational(factorial(n+4),2*factorial(n+1))*x**2/(1+x)**(n+5) for n in range(3)]
D=p[0]-2*p[1]+p[2]
assert s.factor(D)==12*x**2*(x**2-3*x+1)/(x+1)**7
F=s.integrate(D,x)
a,b=(3-s.sqrt(5))/2,(3+s.sqrt(5))/2
total=s.simplify(2*(F.subs(x,a)-F.subs(x,b)))
print('Absolute mass',total)
assert all(s.integrate(f,(x,0,s.oo))==1 for f in p)
M=s.gamma(3+z)*s.gamma(2-z)/2
assert s.simplify(s.expand_func(M*(1-(2-z)+(3-z)*(2-z)/6)-M*z*(z+1)/6))==0
assert [s.integrate(s.cancel(D*x**i),(x,0,s.oo)) for i in [-1,0,1]]==[0,0,1]
assert s.limit(M*(z+1)/6,z,0)==s.Rational(1,6)
# Compute Frechet derivatives by ordered block exponentials then integrate.
V=np.array([[1.,.4],[.4,-1.]])
W=np.array([[.11,-.8],[-.8,.15]])
assert norm(V@W-W@V)>.01
for h in (0.,1.e-10,.1):
    for r in (0.,1.e-11,.07):
        H=np.diag([2*(h+2*r),2*(h+6*r)])
        for n in range(3):
            def deriv(t):
                out=np.zeros((2,2))
                for vs in permutations([V,W][:n]):
                    mat=np.kron(np.eye(n+1),H)
                    for j,v in enumerate(vs):
                        mat[j*2:j*2+2,j*2+2:j*2+4]=v
                    out+=expm(-t*mat)[:2,-2:]
                return out
            L=1.2
            R=quad_vec(deriv,0,L)[0]
            assert norm(R,2)<=L**(n+1)/(n+1)*np.prod([norm(v,2) for v in [V,W][:n]])+1.e-12
print('Two-scale moments and polarised short caps OK')
