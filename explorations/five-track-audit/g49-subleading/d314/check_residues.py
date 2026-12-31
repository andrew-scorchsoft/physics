"""Finite proper-time collars cannot generate the tested cylinder poles.
This verifies algebra only; it does not implement RNS/BV sewing.
"""
import sympy as s
h, a, c = s.symbols('h a c', positive=True)
# a=2*pi*T, c=N.chi, N.N=0. The annulus integral is T to infinity.
f = s.exp(-a*h)*(1+a*h)/h**2
remainder = f-1/h**2
for d, lead in [(0,h**(-2)),(1,-2*h**(-3)),(2,6*h**(-4))]:
    expr = s.diff(f,h,d)
    assert s.limit((expr-lead)*h**(d+1),h,0)==0
    # stronger: actual remainder extends analytically at zero
    assert s.limit(expr-lead,h,0).is_finite
assert s.limit(remainder,h,0)==-a**2/2
assert s.limit(s.diff(remainder,h),h,0)==a**3/3
assert s.limit(s.diff(remainder,h,2),h,0)==-a**4/4
# null-direction derivatives, no differentiation of c because N.N=0
assert s.limit((2*c*s.diff(f,h) + 4*c/h**3)*h**2,h,0) == 0
assert s.limit((4*c*c*s.diff(f,h,2) - 24*c*c/h**4)*h**3,h,0) == 0
b,e,d,k,j = s.symbols('b e d k j')
D=3*e-4*k; E=-b; F=12*j-20*d
assert s.expand(F-2*D+2*E+2*(b-e)-8*(k-e-j)+20*(d-j))==0
print('Three finite-collar residues, analytic remainders and weighted Hessian identity pass')
