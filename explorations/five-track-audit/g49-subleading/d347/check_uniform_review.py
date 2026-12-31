"""Checks for UNIFORM-REVIEW.md. No string field simulation."""
import sympy as sp
import mpmath as mp

h, s, a, d, x = sp.symbols('h s a d x', positive=True)
pi = sp.pi


def lap(f):
    return 4 * h * f.diff(h, 2) + 12 * f.diff(h)


def boundary(f, p):
    base = 4 * h**3 * lap(f).diff(h)
    return base if p == 0 else h * base - 4 * h**3 * lap(f) + 48 * h**3 * f.diff(h)


body = sp.Function('B')(h)
for power in [0, 1]:
    assert sp.expand(boundary(body, power).diff(h) - h**(2+power) * lap(lap(body))) == 0
    assert sp.simplify(boundary(1 - d/h**2, power) - 96 * d * power) == 0
light = 1/(h**2+s**2)
top = light.diff(h, 4)/16
assert sp.cancel(top - lap(lap(h**2 * light))/(256*s**4)) == 0
# Delta sequence from the actual h cutoff, computed without Fourier inversion.
cut = h**3 * (5*h**2-s**2)/(2*(h**2+s**2)**4)
assert sp.cancel(cut.diff(h)+h**2*top) == 0
assert sp.limit(cut, h, sp.oo) == 0 and sp.limit(cut, h, 0) == 0
assert sp.simplify(2*pi**4*sp.integrate((s**2*cut).subs(h, 1), (s, 0, sp.oo))) == pi**5/8
# Check unnormalised moments directly by SWY's radial and angular integrals.
for n in range(5):
    direct = pi**2/64 * 4*pi/(2*n+1) * sp.gamma(n+sp.Rational(3, 2))/(2*a**(n+sp.Rational(3, 2)))
    gaussian = sp.exp(-x**2/(4*a))/(4*pi*a)**sp.Rational(3, 2)
    paired = pi**5/8 * (-1)**n * gaussian.diff(x, 2*n).subs(x, 0)
    assert sp.simplify(direct-paired) == 0
print('Bi-Laplacian boundaries, cutoff delta sequence, unnormalised triplet moments pass')

# Check the imaginary-angle continuation by independent Fourier and modular products.
mp.mp.dps = 38
for ell0, s0 in [('0.17', '0.41'), ('0.25', '4.0'), ('0.9', '0.003'),
                 ('1.4', '3.9'), ('2.3', '0.42')]:
    ell, z = mp.mpf(ell0), mp.mpf(s0)
    q = mp.exp(-mp.pi*ell)
    theta = mp.pi*ell*z
    den = num = mp.mpf(0)
    for k in range(1, int(130/ell)+2):
        w = k**3*q**k/(1-q**(2*k))
        den += w
        num += w*(mp.sin(k*theta)/k)**2
    fourier = -4*num/den
    product = -4*ell**2 * mp.tanh(mp.pi*z)**2
    for k in range(1, int(110*ell)+2):
        u = mp.exp(-2*mp.pi*k/ell)
        v = 2*u*mp.cosh(2*mp.pi*z)
        product *= ((1-v+u*u)/(1+v+u*u))**2 * ((1+u)/(1-u))**4
    assert abs(product - fourier) < mp.mpf('1e-31')
    assert -4*mp.sin(theta)**2 - mp.mpf('1e-31') <= fourier <= 0
print('All five oscillator character comparisons pass, including a zero of the imaginary-angle product')

# Full radial integrals with a hard phase and with H=a^(2/3) in the light chart.
mp.mp.dps = 30
eps = mp.mpf('1e-6')
for n in range(3):
    norm = mp.gamma(n+mp.mpf('1.5'))/2
    def moment(f):
        return mp.quad(lambda r: r**(2*n+2)*mp.exp(-r*r)*f(r), [0, 1, mp.inf])/norm
    phase = moment(lambda r: mp.exp(-eps/r))
    phase_slope = mp.gamma(n+1)/(2*norm)
    assert 0 <= phase-1+eps*phase_slope <= eps**2*mp.gamma(n+mp.mpf('.5'))/(4*norm)
    y = eps**(mp.mpf(1)/3)
    lost = 1-moment(lambda r: mp.exp(-y*r)*(1+y*r+(y*r)**2/2))
    first = eps*mp.gamma(n+3)/(12*norm)
    assert 0 <= first-lost <= y**4*mp.gamma(n+mp.mpf('3.5'))/(16*norm)
print('Uniform phase and moving-cut remainders pass for 0, 2, 4 triplet insertions')
