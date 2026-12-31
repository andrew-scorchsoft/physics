"""D367 hostile checks. Algebra and reduced integrals only; no string vertices.

1 a smooth half-order response whose large-flux tail is exactly |u|, with a nonzero quartic term
2 the terms of the alpha' expansion for which the large-separation surface term vanishes
3 the shifted charge in the D309 toy model: Q-exact changes are flux independent, F-only terms are not
4 the dissolved disk action against the protected charge-one functions of arXiv:2612.27028 (3.69)-(3.71)
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 25

# 1. Measure d^3W exp(-r^2+2u.W), divided by the leading integral: mean u, variance 1/2 per axis.
u, r, h, s, y, z = sp.symbols('u r h s y z', positive=True)


def radial(f, x):
    top = mp.quad(lambda t: t * f(t) * mp.exp(-(t - x) ** 2) * (1 - mp.exp(-4 * t * x)), [0, x, x + 3, x + 12])
    return top / (mp.sqrt(mp.pi) * x)


for x in (mp.mpf('0.2'), mp.mpf(1), mp.mpf(3)):
    got = radial(lambda t: t - 1 / (2 * t), x)
    want = x * mp.erf(x) + mp.exp(-x * x) / mp.sqrt(mp.pi)
    assert abs(got - want) < mp.mpf('1e-18')
smooth = u * sp.erf(u) + sp.exp(-u**2) / sp.sqrt(sp.pi)
jet = sp.series(smooth, u, 0, 8).removeO()
assert all(jet.coeff(u, k) == 0 for k in (1, 3, 5, 7))
quartic = sp.expand(sp.series(sp.exp(u**2) * smooth, u, 0, 6).removeO()).coeff(u, 4)
m2 = sp.Rational(16, 5) / sp.sqrt(sp.pi)
assert sp.simplify(2 * quartic / m2 - sp.Rational(5, 6)) == 0  # (p0+2p1+4p2)/3, p=(1/2,1,0)
print('1 smooth response |u|erf(u)+exp(-u^2)/sqrt(pi): tail |u| only, quartic/m2 =', sp.simplify(2 * quartic / m2))

# 2. Leading light top F0 (D347), inserted powers h^n, measure d^6chi = pi^3 h^2 dh / 2.
F0 = sp.diff(1 / (h**2 + s**2), h, 4) / 16
vals = [sp.simplify(sp.integrate(sp.together(sp.pi**3 * h**(2 + n) * F0 / 2), (h, 0, sp.oo))) for n in range(3)]
assert vals[0] == 0 and sp.simplify(vals[1] * s**2) == 3 * sp.pi**3 / 16
log_coeff = sp.limit(h * sp.pi**3 * h**5 * F0 / 2, h, sp.oo)
assert log_coeff == sp.Rational(15, 4) * sp.pi**3
print('2 insertions h^n: n=0,1,2 give', vals, '; n=3 diverges as', log_coeff, 'log(R^2)')

# 3. Q x=psi, Q zeta=D-F, Q psi=Q D=0. S=Q[zeta(aD/2+iW(x))]. On D=F+i-independent real shift d:
#    S=d(a(d+F)/2+iW)+fermions, fermions give W'(x). Deform W and the coefficient of D.


def toy(F, e, extra=0, a=1):
    W = lambda x: x + e * x**3
    dW = lambda x: 1 + 3 * e * x * x
    # d integral done exactly: exp(-(W-iaF/2)^2/(2a)) * const
    f = lambda x: dW(x) * mp.exp(-(W(x) - 0.5j * a * F) ** 2 / (2 * a)) * (1 + extra * x * x)
    return mp.quad(f, [-12, -4, 0, 4, 12]) / mp.sqrt(2 * mp.pi * a)


for F in (0, 1, 2):
    for e in (0, mp.mpf('0.1')):
        assert abs(toy(F, e) - 1) < mp.mpf('1e-15')
bad = [mp.re(toy(F, 0, mp.mpf('0.1'))) for F in (0, 1, 2)]
assert abs(bad[2] - bad[0]) > 0.05
print('3 Q-invariant deformation: flux independent. Non-invariant x^2 weight:', [mp.nstr(b, 6) for b in bad])

# 4. b^2 -> z. Charge-one action 2 pi y (1-z)/(1+z).
series = sp.series(sp.exp(4 * sp.pi * y * z / (1 + z)), z, 0, 3).removeO()
f = [sp.expand(series.coeff(z, n)) for n in range(3)]
h_paper = [-2, 4 * sp.pi * y, 4 * sp.pi * y - 8 * sp.pi**2 * y**2]
for n in range(3):
    assert sp.simplify(f[n] * sp.factorial(n) / (-2) ** n - sp.Rational(1, 1) * h_paper[n] / h_paper[0]) == 0
j2, j4 = sp.symbols('j2 j4')
full = sp.expand(f[2] + j2 * f[1] + j4)
assert sp.simplify(full / (8 * sp.pi**2 * y**2) - (1 + (j2 - 1) / (2 * sp.pi * y) + j4 / (8 * sp.pi**2 * y**2))) == 0
print('4 disk tower', f, 'matches h0,h1,h2 at charge one; quartic ratio 1+(j2-1)/(2 pi y)+j4/(8 pi^2 y^2)')
print('all passed')
