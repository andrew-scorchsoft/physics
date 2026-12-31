"""D383 exact algebraic/analytic diagnostics, not a microscopic SFT computation."""
import sympy as s
import mpmath as mp

x, y, beta = s.symbols('x y beta', positive=True, real=True)
I = s.I
U = lambda f: y * (s.diff(f,x) + I*s.diff(f,y))
V = lambda f: y * (s.diff(f,x) - I*s.diff(f,y))
Q = s.exp(2*s.pi*(I*x-y))
H = 1+beta/s.sqrt(y)
# Algebraic flat normalisation mismatch in both tangent directions.
BU = lambda f: U(f)-(U(H)/H)*f
BV = lambda f: V(f)-(V(H)/H)*f
for f in [x*y, Q, H*Q, x**2+y**3]:
    assert s.simplify(U(V(f))-V(U(f))-I*(U(f)+V(f))) == 0
    assert s.simplify(BU(BV(f))-BV(BU(f))-I*(BU(f)+BV(f))) == 0
    assert s.simplify((U(V(f))-I*V(f))-y**2*(s.diff(f,x,2)+s.diff(f,y,2))) == 0
assert s.simplify(BU(BV(H*Q))-I*BV(H*Q)) == 0
assert s.simplify(((U(V(H*Q))-I*V(H*Q))/Q)-beta*(2*s.pi*s.sqrt(y)+s.Rational(3,4)/s.sqrt(y))) == 0

# Simple rapidly decreasing BV relative cohomology negative control.
z = s.symbols('z', real=True)
assert s.integrate(s.exp(-z*z),(z,-s.oo,s.oo)) == s.sqrt(s.pi)
assert s.integrate(s.diff(z*s.exp(-z*z),z),(z,-s.oo,s.oo)) == 0

# Actual separated Gaussian scaling: determinant h^2 versus even h^-2.
h = s.symbols('h', positive=True)
r0 = s.symbols('r_0', positive=True)
assert s.integrate(r0*s.exp(-h*r0),(r0,0,s.oo)) == h**-2
for k in range(5):
    assert s.simplify(h**2*s.integrate(r0**(2*k+1)*s.exp(-h*r0),(r0,0,s.oo))-s.factorial(2*k+1)/h**(2*k)) == 0
assert s.simplify(h**2*s.integrate(r0**2*s.exp(-h*r0),(r0,0,s.oo))-2/h) == 0

# D383 moment parity. Use fixed A=1 to check independent gamma moments from (7).
r = s.symbols('r', positive=True)
# exact reduced insertion moment for the relative monomial, after scaling constants
for n in range(6):
    lead = s.gamma(s.Rational(2*n+3,2))/2
    for m in [-1,0,1,2]:
        # condition q-p=2m-1. Pick p,q nonnegative, use any integrable cases.
        d = 2*m-1
        p,q = max(0,-d), max(0,d)
        if n+s.Rational(3+d,2) <= 0: continue
        a = s.integrate(r**(2*n+2+d)*s.exp(-r*r),(r,0,s.oo))
        assert s.simplify(a/lead-s.gamma(n+s.Rational(3+d,2))/s.gamma(n+s.Rational(3,2))) == 0
        assert (q-p)%2 == 1 and 2*m+p-q==1
# Odd Laurent monomials have linearly independent powers plus a constant;
# verify finite samples for the three regular basis powers {-1,1,3}.
atoms = [-1,1,3]
M = s.Matrix([[s.gamma(n+s.Rational(3+d,2))/s.gamma(n+s.Rational(3,2)) for d in atoms]+[-1] for n in range(4)])
assert s.simplify(M.det()) != 0
# Nonanalytic profile sqrt(z) has a common Gamma(3) moment.
assert s.gamma(s.Rational(7,2))/s.gamma(3) == 15*s.sqrt(s.pi)/16

# Leading density scaling: original variables and exponent preserved; measure homogeneity.
A=s.symbols('A', positive=True)
D=lambda f: A*s.diff(f,A)-s.Rational(1,2)*r0*s.diff(f,r0)+s.Rational(1,2)*h*s.diff(f,h)
assert s.simplify(D(h*r0+A*r0**2)) == 0
for n in range(5):
    density=h**2*r0**(2*n+5)*s.exp(-h*r0-A*r0**2)
    # divergence of the parameter-induced vector field in h and r0 is zero
    assert s.simplify(D(density)/density + s.Rational(2*n+3,2)) == 0

# Full D315 common regular radial class: every background Stokes flux
# is an endpoint of r^(2n+3+d) exp(-r^2), d in {-1,1,3}.
# The actual cutoff integral of its derivative must vanish.
for n in range(6):
    for d in [-1,1,3]:
        flux=r**(2*n+3+d)*s.exp(-r*r)
        assert s.limit(flux,r,0,dir='+') == 0
        assert s.limit(flux,r,s.oo) == 0
        assert s.simplify(s.integrate(s.diff(flux,r),(r,0,s.oo))) == 0

# Incomplete gamma derivative: independent analytic n=2, q-p=1 special case.
X = s.symbols('X', positive=True)
P4=1-s.exp(-X)*(1+X+X**2/2+X**3/6)
assert s.simplify(X*s.diff(P4,X)-X**4*s.exp(-X)/6) == 0
assert s.simplify((4*s.pi*beta*X*s.diff(P4,X)).subs(X,1)-2*s.pi*beta/(3*s.E)) == 0
# Numeric independent cutoff derivative and exact upper complementation for several non-integer shapes.
mp.mp.dps=50
for shape in [mp.mpf('1.25'), mp.mpf('2'), mp.mpf('3.5'), mp.mpf('4')]:
    for X0 in [mp.mpf('0.25'),mp.mpf('1'),mp.mpf('9')]:
        # independent integral x = A R_*^2 with R_* fixed and A varied logarithmically.
        Rstar=mp.sqrt(X0)
        lower=lambda ell: mp.quad(lambda t: t**(shape-1)*mp.exp(-t),[0,mp.exp(ell)*Rstar**2])/mp.gamma(shape)
        upper=lambda ell: mp.quad(lambda t: t**(shape-1)*mp.exp(-t),[mp.exp(ell)*Rstar**2,mp.inf])/mp.gamma(shape)
        expected=X0**shape*mp.exp(-X0)/mp.gamma(shape)
        assert mp.almosteq(mp.diff(lower,0),expected,rel_eps=mp.mpf('1e-40'),abs_eps=mp.mpf('1e-40'))
        assert mp.almosteq(mp.diff(upper,0),-expected,rel_eps=mp.mpf('1e-40'),abs_eps=mp.mpf('1e-40'))
        transported=lambda ell: mp.gammainc(shape,0,mp.exp(ell)*(Rstar*mp.exp(-ell/2))**2)/mp.gamma(shape)
        assert abs(mp.diff(transported,0)) < mp.mpf('1e-42')

print('Flat central BV mismatch, relative cohomology, integer separated powers, odd moment test, and exact background cutoff flux all pass.')
