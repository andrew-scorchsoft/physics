"""Transfer-averaged cut and subtraction checks for D363. No physical spectral model."""
from math import ceil, sqrt, pi
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import roots_legendre

z, h, v, a, r, d = sp.symbols("z h v a r d", real=True)
nodes = [j*sp.I for j in range(1, 6)]  # epsilon=1 in these tests
weights = [1/sp.prod([x-y for y in nodes if x != y]) for x in nodes]


def probe(f):
    return sp.cancel(sum(w*f.subs(z, x) for x, w in zip(nodes, weights)))


V = z**2 + h**2 + (h-z)**2
assert probe(V**2/8) == sp.Rational(1, 2)
for m in range(5):
    assert probe(z**m) == int(m == 4)
for pole, orient in ((v, 1), (h-v, -1)):
    expected = orient/sp.prod(pole-x for x in nodes)
    for kernel in (1/(pole-z), z**2/(pole**2*(pole-z))):
        assert sp.cancel(probe(orient*kernel)-expected) == 0
for j in range(13):
    f = sp.legendre(j, 1-2*d*r)
    assert sp.expand(-sp.diff(r*(1-d*r)*sp.diff(f, r), r) - d*j*(j+1)*f) == 0
print("Exact X projection, five-node kernels with both orientations, 13 angular identities")

# Compact C^5 weight on [1,2]. All integrations by parts have vanishing boundaries.
psi = sp.factor((r-1)**6*(2-r)**6/sp.beta(7, 7).expand(func=True))
assert sp.integrate(psi, (r, 1, 2)) == 1
# Variable rational crossed kernel, evaluated together with D_delta^2 by product rule.
psi_der = [sp.lambdify(r, sp.diff(psi, r, i), "numpy") for i in range(5)]
x, w = roots_legendre(540)
rr = (3+x)/2
ww = w/2
pn = np.array([f(rr) for f in psi_der])
for energy in (4, 9, 41, 128, 523):
    delta = 1/energy
    xx = 1-2*delta*rr
    J0 = ceil(sqrt(energy))
    N = 220
    P = np.polynomial.legendre.legvander(xx, N).T
    J = np.arange(N+1)
    for crossed in (0, 1):
        g = pn.astype(complex)
        for j in range(1, 6):
            den = (1-delta*rr+1j*j*delta) if crossed else (1-1j*j*delta)
            # Solve den*f=g, den*f^(i)+i*den'*f^(i-1)=g^(i)
            g[0] /= den
            for i in range(1, 5):
                g[i] = (g[i]+i*crossed*delta*g[i-1])/den
        l = rr*(1-delta*rr)
        lp = 1-2*delta*rr
        lpp = -2*delta
        D2 = (l*l*g[4]+4*l*lp*g[3]+(3*l*lpp+2*lp*lp)*g[2]+lp*lpp*g[1])
        I = P@(ww*g[0])
        K = P@(ww*D2)
        assert np.max(np.abs(K-(delta*J*(J+1))**2*I)) < 4e-5
        B0 = ww@np.abs(g[0])
        B2 = ww@np.abs(D2)
        # Add a rigorous formula for the omitted-spin envelope using numerical B2.
        tot = (2*J+1)@np.abs(I) + B2*energy**2/(N+1)**2
        assert tot <= (9*B0+B2)*energy
        assert (J0+1)**2 <= 9*energy and energy <= (J0+1)**2
        assert abs(np.sum((2*J[J0+1:]+1)/(J[J0+1:]*(J[J0+1:]+1.0))**2)
                   + 1/(N+1)**2 - 1/(J0+1)**2) < 1e-14
print("Both cut smears checked to spin 220 at five energies, including high-spin envelope")

# Averaged boundary Cauchy kernel for a smooth-enough window chi on [1,2].
# Direct principal value against u vs. polynomial subtraction of the singularity.
u = sp.symbols("u", real=True)
chi = psi.subs(r, u)
gfun = sp.lambdify(u, chi*u*u, "numpy")
for pole, scale in ((30., 20.), (120., 100.), (-30., 20.), (1100., 100.)):
    q = pole/scale
    direct = -scale/pole**2 * quad(gfun, 1, 2, weight="cauchy", wvar=q,
                                    epsabs=2e-11)[0]
    if 1 < q < 2:
        direct += 1j*pi*scale/pole**2*gfun(q)
    phi = quad(lambda t: (gfun(t)-gfun(q))/(q-t) if t != q else 0., 1, 2)[0] if 1<q<2 else 0.
    if 1 < q < 2:
        phi += gfun(q)*(np.log(abs((q-1)/(q-2)))+1j*pi)
    else:
        phi = quad(lambda t: gfun(t)/(q-t), 1, 2)[0]
    alternative = scale*phi/pole**2
    assert abs(direct-alternative) < 1e-10, (direct, alternative)
assert sp.integrate(v**-4, (v, 1, sp.oo)) == sp.Rational(1, 3)
print("Averaged positive/negative Cauchy boundary and v^(-4) integral checked")
