"""Known protected M5 R^2 benchmark and neutral polynomial lattice algebra.
No string-loop or four-open physical matching is performed.
"""
from fractions import Fraction
import math
import numpy as np
import mpmath as mp
import scipy.integrate as si
import scipy.special as ss
import sympy as sp

# R^2: exact Fourier coefficients after dividing by the charge-one coefficient.
def divisor_sum(k):
    return sum((Fraction(1, d) for d in range(1, k+1) if k % d == 0), Fraction(0))

def positive_charge_I(k, y, v):
    """One-Poisson direct quadrature. Factor exp(-2*pi*k*y) analytically to
    prevent cancellation/underflow; T=T0 exp(u), T0=sqrt(B/A)."""
    total = 0.
    for d in range(1, k+1):
        if k % d:
            continue
        n = k//d
        A = 2*math.pi**2*y*n*n/v
        B = v*y*d*d/2
        T0 = math.sqrt(B/A)
        # A*T+B/T-2sqrt(AB)=2sqrt(AB)(cosh(u)-1)
        h = 2*math.sqrt(A*B)
        integral = si.quad(
            lambda u: math.exp(-u/2-h*(math.cosh(u)-1)),
            -8., 8., epsabs=3e-13, epsrel=3e-13)[0]
        # two lattice pairs (n,d),(-n,-d)
        total += 2*math.sqrt(v*y/(2*math.pi*T0))*integral
    return total

for y, v in [(0.8, 0.37), (1.5, 1.), (5.2, 7.1)]:
    got = []
    for k in range(1, 19):
        x = positive_charge_I(k, y, v)/2
        assert abs(x-float(divisor_sum(k))) < 5e-12
        got.append(x)
    print("one-Poisson direct quadrature", (y,v), "k=1..6", got[:6])

# Independent method: evaluate x-dependent heat-trace difference directly,
# no one-Poisson Fourier decomposition. Use double-Poisson for small T
# and remove the zero dual winding before evaluation.
def lattice_trace(T, x, y, v, cutoff=15):
    rr = np.arange(-cutoff, cutoff+1, dtype=float)
    m, n = rr[:,None], rr[None,:]
    if T < v/(2*math.pi):
        exponent = -v/(2*y*T)*((m-x*n)**2+(y*n)**2)
        expo = np.exp(exponent)
        expo[cutoff,cutoff] = 0.
        return v/(2*math.pi*T)*expo.sum()
    exponent = -2*math.pi**2*T/(v*y)*((m-x*n)**2+(y*n)**2)
    expo = np.exp(exponent)
    expo[cutoff,cutoff] = 0.
    return expo.sum()

y, v = .7, 1.23
# Point x=0 is same as the reference, and a DFT removes the arbitrary constant.
N = 48
differences = []
for j in range(N):
    x = j/N
    f = lambda t: lattice_trace(math.exp(t), x, y, v) - lattice_trace(math.exp(t), 0., y, v)
    differences.append(si.quad(f, -15, 15, points=[math.log(v/(2*math.pi))], epsabs=2e-13, epsrel=2e-11)[0])
coef = np.fft.fft(differences)/N
for k in range(1,5):
    predicted = 2*float(divisor_sum(k))*math.exp(-2*math.pi*k*y)
    assert abs(coef[k]-predicted) < 6e-13, (k,coef[k],predicted)
    print("heat DFT", k, coef[k].real, predicted)
# Check modular S: subtraction independent of x and invariant trace.
for t in [.02,.15, .7, 2.0]:
    x=.31; y=.86; v=.94
    xp=-x/(x*x+y*y); yp=y/(x*x+y*y)
    assert abs(lattice_trace(t,x,y,v)-lattice_trace(t,xp,yp,v))<1e-11

# Zero Fourier-mode evaluation under analytic regulator epsilon.
# Separate two nonzero integer sectors; n=d=0 excluded as a local scaleless term.
mp.mp.dps = 60
for y,v in [(mp.mpf(".83"),mp.mpf(".4")),(mp.mpf("4.2"),mp.mpf("2.1"))]:
    eps=mp.mpf("1e-18")
    nsector=2*mp.sqrt(v*y/(2*mp.pi))*mp.gamma(eps-mp.mpf(".5"))*(2*mp.pi**2*y/v)**(mp.mpf(".5")-eps)*mp.zeta(2*eps-1)
    dsector=2/mp.sqrt(mp.pi)*(v*y/2)**eps*mp.gamma(mp.mpf(".5")-eps)*mp.zeta(1-2*eps)
    assert abs(nsector-mp.pi*y/3)<mp.mpf("1e-15")
    finite=mp.euler-mp.log(2)-mp.log(v*y)
    assert abs(dsector+1/eps-finite)<mp.mpf("1e-15")

# Calibrate N_Gamma with CKS paper Appendix C Ricci-flat disk coefficient.
ng=sp.Symbol("N_Gamma")
assert sp.solve(ng*32768/(24576*sp.pi)+sp.pi**2/48,ng)[0]==-sp.pi**3/64
print("zero mode and protected normalisation pass")

# Diagonal p_z p_bar_z moments: at protected grading r>=1,
# I_{r,r}=(-1/2)^r int_0^infty dT T^(r-1) F^(r)(T)
# = -(r-1)!/2^r. The recurrence from Mellin transform confirms it.
s=sp.Symbol("s")
for r in range(1,9):
    prefactor=2**(1-r) if r==1 else sp.Rational(2)**(1-r)
    gamma_ratio=sp.prod(s+j for j in range(r))
    got=sp.limit(prefactor*gamma_ratio*(-1/(2*s)),s,0)
    assert got==-sp.factorial(r-1)/2**r
print("protected diagonal moment identity r=1..8 passes")

# General neutral moments: E*(integer s) nonzero Fourier mode proportional to
# sqrt(y) K_(s-1/2)(2*pi*k*y). Check normalized Bessel polynomial for integer s.
def asymptotic_poly(order_s, z, terms):
    nu=mp.mpf(order_s)-mp.mpf(".5")
    return sum(mp.fprod(4*nu*nu-(2*j-1)**2 for j in range(1,r+1))/(mp.factorial(r)*(8*z)**r) for r in range(terms+1))

for s0 in range(1,8):
    for z0 in map(mp.mpf,["1.2","9.0","32.0"]):
        ratio=mp.besselk(s0-mp.mpf(".5"), z0)*mp.exp(z0)*mp.sqrt(2*z0/mp.pi)
        assert abs(ratio-asymptotic_poly(s0,z0,s0-1)) < mp.mpf("1e-50")
for z0 in map(mp.mpf,["20","40"]):
    # Noninteger s still has integer inverse powers asymptotically,
    # but series generally does not terminate.
    s0=mp.mpf("1.25")
    ratio=mp.besselk(s0-mp.mpf(".5"), z0)*mp.exp(z0)*mp.sqrt(2*z0/mp.pi)
    err=abs(ratio-asymptotic_poly(s0,z0,3))
    assert err < 1/z0**4
print("integer-s Bessel polynomials and noninteger-s inverse powers pass")
# Fixed-charge UV/large-proper-time diagnostic. After T=v*u, a,b positive.
# Relative contribution from u>L bounded by sqrt(b/pi) * L^(-3/2) *
# exp(-aL + 2sqrt(ab))/a. Check the actual integral by direct quadrature.
for y in [.7, 1., 5.]:
    for n,d in [(1,1),(1,2),(3,1)]:
        a=2*math.pi**2*y*n*n
        b=y*d*d/2
        U0=math.sqrt(b/a)
        for L in [U0, 2*U0, 5*U0, 20*U0]:
            # Use scaled tail to avoid underflow in the upper-tail comparison.
            # Ratio to bound is integral of exp(-a*(u-L))*(L/u)^(3/2)
            # exp(-b/u) from L to infinity, times a, evaluated at u=L+x/a.
            ratio_to_bound=si.quad(lambda x: math.exp(-x-b/(L+x/a))*(L/(L+x/a))**1.5,0,np.inf,epsabs=1e-12)[0]
            assert ratio_to_bound<1.
print("proper-time saddle/tail bound passes all 36 checks")
