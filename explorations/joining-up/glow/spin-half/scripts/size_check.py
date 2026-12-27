"""Two checks on size.py.  1. The log formula for slow kicks, against direct integration with exact kinematics and gamma traces.
2. The sum over pairs, against the earlier referee's code (../../referee-gap-code/finite_age.py) with our Dirac strength put in."""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'referee-gap-code'))
import finite_age as fa, size
from dirac import slash, I4, eta
from mix_small import strength
rng = np.random.default_rng(3); q0, q1 = .01, .05; N = 60000
for y in (2.6, 6.):
    u = np.exp(rng.uniform(2*np.log(q0), 2*np.log(q1), (2, N))); w = y/2; e1 = (y*y+u[1]-u[0])/(2*y); k = np.sqrt(e1**2+u[0]); jac = 4*np.pi*k/2/(2*y)
    c = rng.uniform(-1, 1, N); qq = np.sqrt(w*w-1); s = np.sqrt(1-c*c); o = np.zeros(N); f = np.full(N, w)
    q = np.stack([f, qq*s, o, qq*c], 1); r = np.stack([f, -qq*s, o, -qq*c], 1); p1 = np.stack([e1, o, o, k], 1); p2 = q+r-p1; M = 0
    for p in (p1, p2): l = q-p; M = M+(slash(l)+I4)/(1-np.einsum('ni,ij,nj->n', l, eta, l))[:, None, None]
    X2 = np.einsum('nij,njk,nkl,nli->n', slash(q)+I4, M, slash(r)-I4, M).real             # M is its own Dirac conjugate
    print(f"pair mass {y}: direct / formula = {np.mean(jac*X2)*(2*np.log(q1/q0))**2/((np.pi/2)*(2*np.log(q1/q0))**2*strength(y)):.4f}")
fa.Phi_X2 = lambda y: strength(max(y, 2.00001))*np.sqrt(1-4/max(y, 2.00001)**2)/(8*np.pi)
for K in (1.8e8, 1e9, 3.5e9): print(f"K = {K:.1e} eV: energy {fa.eVcm3(fa.eps(5.11e5, K)):.3e} (referee's code) and {size.made(K)[0]:.3e} eV/cm^3")
