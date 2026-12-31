"""D371. Finite checks of the two connected integrals and independent modular comparison."""
from fractions import Fraction as F
import mpmath as mp
import sympy as s

# Compute the connected bulk integrals with no divisors as input.
def partitions(n, bound):
    if n == 0:
        yield ()
    for row in range(1, min(n, bound)+1):
        for tail in partitions(n-row, row):
            yield (row,) + tail

def moments(n):
    z = m = 0
    for rows in partitions(n, n):
        z += 1
        m += sum(i*r+r*(r-1)//2 for i, r in enumerate(rows))
    return z, m

N = 28
Z, M = zip(*(moments(i) for i in range(N+1)))
L, B = [F(0)], [0]
ratios = {}
for k in range(1, N+1):
    L.append(F(Z[k]) - sum(F(i,k)*L[i]*Z[k-i] for i in range(1,k)))
    B.append(M[k] - sum(B[i]*Z[k-i] for i in range(1,k)))
    # L=log Z, B=M/Z. Include the third radial moment and both sources.
    pin = 1 + B[k]/(k*L[k])
    ratios[k] = L[k]*pin/s.sqrt(k)
    if k in (1,2,3,4,5,6,9,12):
        print(k, 'bulk', L[k], 'D/zeta', B[k], 'pinned', pin, 'relative', ratios[k])
assert L[2] == F(3,2) and B[2] == 2
assert Z[2] == 2 and ratios[2] != L[2]/s.sqrt(2)
# Only now compare with the two divisor identities.
for k in ratios:
    ds = [j for j in range(1,k+1) if k % j == 0]
    assert L[k] == sum(F(1,j) for j in ds)
    assert B[k] == sum(j*(j-1) for j in ds)
    assert s.simplify(ratios[k]-s.sqrt(k)*sum(F(1,j*j) for j in ds)) == 0
print('Connected integrals and the amplitude agree through', N)

pi = s.pi
# Single instanton, alpha'=tau2=1. No amplitude normalisation input.
gs = 16*pi**s.Rational(5,2)
b = s.sqrt(gs)/(2**s.Rational(3,2)*pi**s.Rational(3,4))
pre = 2**6*pi**-10/(64*pi**2)*(2*pi)**(6-8)
pre *= b**2*(b/(256*24))**2*3*2**9*pi**3*4*pi**2
def radial(n):
    power = s.Rational(n+1,2)
    return (16*pi**3)**power*s.gamma(power)/2
A8 = pre*radial(6)/15*24
A10 = pre*radial(5)/3*2*pi**2*24*3
assert A8 == 4*pi**4 and A10 == 32*pi**4
k, y, ap, bpin = s.symbols('k y alpha_prime pin', positive=True)
C = pi**3*y
r3 = (16*k*C)**s.Rational(3,2)*s.gamma(3)/s.gamma(s.Rational(3,2))
external = k**2*k**-4/s.sqrt(k)
ratio = external*s.sqrt(k)*k**2
assert s.simplify(ratio) == 1
assembled = ratio*A8*ap**4/y**2 * 2*pi**2*ap*r3*bpin/(8*k*C)**2
assert s.simplify(assembled - A10*ap**5*y**(-s.Rational(5,2))*bpin/s.sqrt(k)) == 0
print('Absolute prefactors, radial integrations and symbolic powers passed.')

# Cyclic tree via log Gamma through weight 5.
x,z = s.symbols('x z')
terms = [0]*4
for a,c in ((x,z),(x,-x-z),(z,-x-z)):
    v = {n:s.zeta(n)*(a**n+c**n-(a+c)**n)/n for n in range(2,6)}
    for j, coeff in enumerate([v[2],v[3],v[4]+v[2]**2/2,v[5]+v[2]*v[3]]):
        terms[j] -= coeff/(a*c)
expected = [pi**2/2, 0, pi**4*(x**2+x*z+z**2)/24, -pi**2*s.zeta(3)*x*z*(x+z)/2]
assert all(s.simplify(a-b) == 0 for a,b in zip(terms, expected))
print('Cyclic disk tree passed.')

# Poisson heat integral at t=(pi*d/(n*y))*exp(u). Keep both signs.
# Work scaled by exp(2*pi*k*y). A positive integrand avoids Fourier cancellation.
def heat(k, y):
    z = 2*mp.pi*k*y
    H = mp.mpf(3)
    def f(u):
        return 2*mp.cosh(u)*mp.exp(-z*(mp.cosh(u)-1))
    # On [H,infinity), cosh(u)<=coth(H)*sinh(u).
    err = f(H)/(mp.sinh(H)*z)
    assert err < mp.mpf('1e-65')
    integral = mp.quad(f,[0,mp.mpf('.25'),1,H])
    coef = 0
    for n in range(-k,k+1):
        if n and k % n == 0:
            d = k//n
            coef += 2*y**mp.mpf('1.5') * mp.pi*d/(n*y)
    return coef*integral/(4*mp.pi), coef*err/(4*mp.pi)

for k in (1,2,3,4,6,9):
    values = []
    for dps in (48,73):
        mp.mp.dps = dps
        y = mp.mpf('3.25')
        z = 2*mp.pi*k*y
        v, err = heat(k,y)
        values.append(v)
    assert abs(values[0]-v)<mp.mpf('1e-43') and err<mp.mpf('1e-62')
    bess = mp.sqrt(2*z/mp.pi)*mp.exp(z)*mp.besselk(1,z)
    assert 0 < 1+3/(8*z)-bess < 15/(128*z**2)
    ratio = mp.mpf(str(ratios[k].evalf(71)))
    assert abs(v/ratio-bess)<mp.mpf('1e-60')
print('Positive-mode heat integrals, Bessel check and asymptotic bounds passed.')
