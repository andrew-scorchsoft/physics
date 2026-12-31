"""Independent dispersion checks. No external input, no D3 dynamics."""
from math import prod, pi
import numpy as np
from scipy.special import roots_legendre, eval_legendre
from scipy.integrate import quad
import sympy as sp

# Eliminate arbitrary affine subtractions by interpolation, also for n=0,1.
a, z, p, q = sp.symbols("a z p q")
for n in range(8):
    f = (z/a)**n/(a-z)
    diff = sp.cancel(f - z**2/a**2/(a-z))
    assert sp.cancel(sp.diff(diff, z, max(2, n))) == 0
    if n < 3:
        assert sp.cancel(diff - ((q-z)*diff.subs(z,p)+(z-p)*diff.subs(z,q))/(q-p)) == 0

# Uniform spectral slab in physical energy squared. The crossed slab shifts
# with transfer on the s-axis. Compare exact logarithms to kernel quadrature.
X, W = roots_legendre(90)
r = (X+2)/2
w = W*(1-X**2)**6
w /= sum(w)
eps = .37
h = eps*r
nodes = 1j*eps*np.arange(1,6)
coeff = np.array([1/prod(z0-zz for zz in nodes if zz != z0) for z0 in nodes])
L, H = 1.2, 3.9
v = (L+H+(H-L)*X)/2
for cross in (False, True):
    shift = h[:,None] - nodes if cross else np.tile(nodes, (len(r),1))
    logs = np.log(H-shift)-np.log(L-shift)
    direct = w @ logs @ coeff
    integrand = 1/np.prod(v[:,None,None]-shift[None,:,:], axis=2)
    kernel = (H-L)/2 * (W @ integrand @ w)
    assert abs(direct-kernel) < 1e-12
print("Affine elimination and both physical spectral slabs passed")

# Sharp power of angular test on the unitarity disk: populate low even waves.
for N in (8, 32, 128, 512):
    delta = 1/(8*N*(N+1))
    J = np.arange(0,N+1,2)
    angular = eval_legendre(J[:,None], 1-2*delta*r) @ w
    assert min(angular) > .75
    assert delta*((2*J+1) @ angular) > .045
print("Angular sum grows at least as a constant times v/epsilon on disk data")

# A crossing-symmetric control with identical cuts and changed local quartic.
y, s = sp.symbols("y s", positive=True)
rho = y**2/(1+y)**3
decomp = s**2/(1+s)**3*(1/(y-s)-1/(y+1)) + (2*s+1)/(1+s)**2/(1+y)**2 - 1/(1+s)/(1+y)**3
assert sp.cancel(decomp-rho/(y-s)) == 0
for j in range(7):
    for k in range(j,j+4):
        moment = sp.integrate(z**(2*k)*sp.legendre(2*j,z),(z,-1,1))/2
        product = prod(sp.Rational(2*k-2*m, 2*k+2*m+3) for m in range(j))/sp.Integer(2*k+1)
        assert product == moment
for j in (1,4,16,64,256):
    k = 4*(1+j)**2
    assert prod((2*k-2*m)/(2*k+2*m+3) for m in range(j)) >= .75

def gpos(s):
    return (1+4*s+3*s*s-2*s*s*(np.log(s)-1j*pi))/(2*(1+s)**3)

def gneg(x):
    # Expand the integral on t=y/(1+y) near the removable point x=1.
    out = np.empty_like(x)
    m = abs(x-1) < .4
    coeff = [2/((k+1)*(k+2)*(k+3)) for k in range(42)]
    out[m] = np.polynomial.polynomial.polyval(1-x[m], coeff)
    r0 = x[~m]
    out[~m] = (1-4*r0+3*r0**2-2*r0**2*np.log(r0))/(2*(1-r0)**3)
    return out

for value in (.01, .5, .75, 1., 2., 60.):
    independent = quad(lambda y: y**2/((1+y)**3*(y+value)), 0, np.inf, epsabs=1e-13)[0]
    assert abs(gneg(np.array([value]))[0]-independent) < 1e-11

U, wt = roots_legendre(240)
P = eval_legendre(np.arange(0,14,2)[:,None],U)
for S in (.05, .25, 1., 2., 20., 60.):
    V = S**2*(3+U**2)/2
    D = V*gneg(S*(1-U)/2)*gneg(S*(1+U)/2)
    E = V**2*np.sinc(np.sqrt(V)/pi)**10
    waves = [P @ (wt*(gpos(S)*D + lam*E))/(64*pi) for lam in (-1,0,1)]
    assert np.all(waves[0].imag == waves[2].imag)
    assert all(np.all(abs(f)**2 <= f.imag) for f in waves)
    assert abs(waves[0][0].real-waves[2][0].real) > 0

# Exponential growth survives smearing. Compare two imaginary energies to
# the asymptotic slope, removing the algebraic prefactor Y^(4-10).
def scaled_log(Y):
    V = (1j*Y)**2+h**2+(h-1j*Y)**2
    return np.log(abs(w @ (V**2*np.sinc(np.sqrt(V)/pi)**10)))+6*np.log(Y)

assert abs((scaled_log(32)-scaled_log(24))/8-10*np.sqrt(2)) < .004
print("Stieltjes identity, angular lower bound, sample elastic disks and exponential type passed")
