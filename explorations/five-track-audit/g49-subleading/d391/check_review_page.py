"""Independent exact tests of flux and the additional hard-measure caveat."""
import sympy as s
a,alpha,mu3,mum=s.symbols("a alpha mu3 mum")
# Charge normalization using stated RR units; c1^2 gives integer mn on T4.
v=s.simplify(((2*s.pi)**-3*alpha**-2)/(2*s.pi)*(2*s.pi*alpha)**2/2)
assert v==1/(8*s.pi**2)
m,n=s.symbols('m n',integer=True)
assert s.simplify(v*(2*s.pi)**2*2*m*n)==m*n
# Flat Pontryagin class descent: A-hat starts at 1−p1/24.
pT,pN,e=s.symbols("pT pN e")
term=s.series(s.sqrt((1-e*pT/24)/(1-e*pN/24)),e,0,2).removeO()
assert s.simplify(term.coeff(e)-(pN-pT)/48)==0
# Explicit finite-wave hard-source family, tight but non-uniform as R→∞.
q,R=s.symbols('q R', positive=True)
g=1+a*(1-s.exp(-R**2*q**2))
assert s.limit(s.limit(g,q,0),R,s.oo)==1
assert s.limit(s.limit(g,R,s.oo),q,0)==1+a
# Radial divergence of a six-dimensional neutral shell at each finite cutoff.
r,L,Om=s.symbols('r L Om',positive=True)
M=s.Function('M')
J=a*(M(r)-M(r/L))/(Om*r**5)
assert s.simplify(s.diff(J*r**5,r)/r**5 - a*(s.diff(M(r),r)-s.diff(M(r/L),r))/(Om*r**5))==0
# Explicit Gaussian version.
h=a*(s.exp(-q*q/4)-s.exp(-R*R*q*q/4))
assert s.limit(s.limit(h,q,0),R,s.oo)==0
assert s.limit(s.limit(h,R,s.oo),q,0)==a
print("Independent charge units, A-hat sign, radial divergence and source-transport counterexample passed.")
