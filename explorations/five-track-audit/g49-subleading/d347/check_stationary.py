"""D347 algebraic and integral checks, not a simulation of string vertices."""
import mpmath as mp
import sympy as sp

w1, w2, b1, b2, u, a, j, B, C, E, z = sp.symbols("w1 w2 b1 b2 u a j B C E z")
r = w1 * b1 + w2 * b2
Y = sp.Matrix([[w1, -b2], [w2, b1]])
assert sp.expand(Y.det() - r) == 0
Y4 = sp.diag(*([Y] * 4))
block = sp.BlockMatrix([[sp.ZeroMatrix(8, 8), Y4],
                        [-Y4.T, sp.ZeroMatrix(8, 8)]]).as_explicit()
assert sp.simplify(block.det() - r**8) == 0
axis = {w1: u/sp.sqrt(2*a), w2: 0, b1: u/sp.sqrt(2*a), b2: 0}
assert sp.simplify(block.subs(axis).det() - u**16/(2*a)**8) == 0
assert block.subs({b1: 0, b2: 0}).rank() == 8
assert block.subs(axis).rank() == 16
assert block.subs(axis).subs(u, 0).rank() == 0
assert 32 - (16 + 16 + 4 + 4 - 16) == 8

# BPZ dual test c dc dxi exp(-5phi/2) S.
ghost_number, picture = 2 - 1, 1 - sp.Rational(5, 2)
hphi = -sp.Rational(5, 2)*sp.Rational(1, 2)/2
assert ghost_number == 1 and picture == -sp.Rational(3, 2)
assert -1 + 0 + 1 + hphi + sp.Rational(5, 8) == 0
phi, bdc, etadxi = z**5, 1/z**2, 1/z**2
terms = [phi*bdc*sp.diff(etadxi, z), sp.diff(phi*bdc*etadxi, z)]
assert terms == [-2, 1] and -sum(terms)/4 == sp.Rational(1, 4)
for first in [-1,1]:
    spin = sp.diag(sp.I*first, -sp.I*first)
    assert spin * (-sp.I*first) == sp.diag(1, -1)

# Count independent momenta with mixed leaves and pure vertices of valence ≥3.
for mixed in [2, 3]:
    for pure in range(mixed - 1):
        edges = mixed + pure - 1
        independent = edges - pure
        assert 4*independent - 2*edges > 0
k, L = sp.symbols("k L", positive=True)
for p in [sp.Integer(1), sp.Rational(3, 2)]:
    moment = sp.integrate(k**(3-2*p)*sp.exp(-p*L*k*k), (k, 0, sp.oo))
    assert sp.simplify(moment - sp.gamma(2-p)*(p*L)**(p-2)/2) == 0

# Three-line integral, equal stubs. Integrate (st+sv+tv)^(-2)
# over s,t,v≥1. Integrating v and t gives the one-dimensional form.
s, t = sp.symbols("s t", positive=True)
prim = sp.log(((s+1)*t+s)/(s+t))/s**2
assert sp.factor(sp.diff(prim, t)-1/((s+t)*(s*t+s+t))) == 0
mp.mp.dps = 28
one = mp.quad(lambda x: mp.log((x+1)**2/(2*x+1))/x**2, [1, mp.inf])
assert mp.almosteq(one, 3*mp.log(mp.mpf(4)/3))
# Invert s,t before either integration.
two = mp.quad(lambda x: mp.quad(lambda y: 1/((x+y)*(x+y+1)), [0, 1]), [0, 1])
assert mp.almosteq(one, two)
assert 3 - 2*2 == -1  # A repeated massless denominator would give a logarithm.

# Stationarity with an unspecified quadratic correction to r.
d = sp.symbols("d")
radial = j/(2*a) + d*j**2
exponent = -a*radial**2 + j*radial + B*radial**3 + C*j*radial**2 + E*j**2*radial
assert sp.factor(sp.expand(exponent).coeff(j, 3) -
                 (B+2*a*C+4*a**2*E)/(8*a**3)) == 0
print("SWY lifted minor rank 16, one CP rank 8, formal nullity ≥8.")
print("Ghost-picture coefficient 1/4 up to ordering, torus rotations pass.")
print("Soft tree bounds pass. Equal-stub cubic × (4π)^4 L =", mp.nstr(two, 14))
print("Stationary cubic independent of the second radial correction.")
