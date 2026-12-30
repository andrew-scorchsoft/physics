#!/usr/bin/env python3
"""Final read of Gravity 47: the five-channel statement, the corollary and a lighter X'. Needs numpy, scipy, jax. About a minute.
The nu K pi coefficients are typed from 2605.17525 (B.2 and C.10); other widths come from ../check.py. The search is new."""
import os; os.environ['JAX_PLATFORMS'] = 'cpu'
import sys, numpy as np, jax, jax.numpy as jnp
from scipy.optimize import minimize
jax.config.update('jax_enable_x64', True)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import check
rng = np.random.default_rng(4747); V = check.V; E3 = np.eye(3)
print('A. phase space open: m_p - m_K+ - m_pi0 = %.0f MeV, m_p - m_K0 - m_pi+ = %.0f MeV' % (938.27 - 493.68 - 134.98, 938.27 - 497.61 - 139.57))
# |C_dsu|^2, |C_sud|^2, Re, Im of C_dsu C_sud^*;  C_dsu = -N12, C_sud = N21
Q = {}
for n, (a, b, c, d) in {'pi+K0 (B.2)': (.137, .135, .2, 0), 'pi0K+ (B.2)': (.019, .075, -.037, 0), 'pi+K0 (C.10)': (.136, .277, .23, .026), 'pi0K+ (C.10)': (.02, .152, -.061, -.013)}.items():
    Q[n] = np.array([[a, (c - 1j*d)/2], [(c + 1j*d)/2, b]]); print('   %-13s smallest eigenvalue %.4f, largest %.4f' % (n, *np.linalg.eigvalsh(Q[n])))
def vecs(x):
    z = x[:21] + 1j*x[21:]; u = lambda v: v/jnp.sqrt(jnp.sum(abs(v)**2))
    def pair(p, q): p = u(p); q = q - p*jnp.vdot(p, q); return p, u(q)
    return u(z[:3]), pair(z[3:6], z[6:9]), pair(z[9:12], z[12:15]), pair(z[15:18], z[18:21])
ub = jnp.array(V[0].conj()); I = jnp.eye(3)
def ops(x, k1, k2):
    a, dc, ec, e = vecs(x); ip = jnp.vdot
    C1 = [[k1*ip(a, ub)*ip(dc[b], e[l]) + k2*ip(dc[b], ub)*ip(a, e[l]) for b in (0, 1)] for l in (0, 1)]
    C2 = [[k1*(ip(a, ub)*ip(ec[l], I[b]) + ip(a, I[b])*ip(ec[l], ub)) for b in (0, 1)] for l in (0, 1)]
    N = lambda al, be: k1*ip(a, I[al])*dc[be].conj() + k2*ip(dc[be], I[al])*a.conj()
    return C1, C2, N(0, 0), N(0, 1), N(1, 0)
qf = lambda M, p, q: (M[0, 0]*jnp.sum(abs(p)**2) + M[1, 1]*jnp.sum(abs(q)**2) + 2*jnp.sum(M[0, 1]*p.conj()*q).real).real
def total(F, five):
    P, K, n2, q2, q3 = [[np.array(m) for m in f] if isinstance(f, list) else f for f in F]
    def g(x, k1, k2):
        C1, C2, n11, n12, n21 = ops(x, k1, k2)
        s = sum(qf(P[l], C1[l][0], C2[l][0]) + qf(K[l], C1[l][1], C2[l][1]) for l in (0, 1)) + qf(q3 if five else q2, n12, n21)
        return s if five else s + n2*jnp.sum(abs(n11)**2)
    return g
def least(g, k1, k2, starts=14):
    f = jax.jit(jax.value_and_grad(lambda x: jnp.log(g(x, k1, k2)))); b = (9e9, None)
    for _ in range(starts):
        x = rng.normal(size=42)
        for _ in range(3): s = minimize(lambda q: [np.asarray(t, float) for t in f(q)], x, jac=True, method='BFGS', options=dict(maxiter=500, gtol=1e-7)); x = s.x
        b = min(b, (float(s.fun), x), key=lambda t: t[0])
    return np.exp(b[0]), b[1]
print('B. five proton channels only (nu K pi, no nu K+ or nu pi+): least rate in units K1^2 (0.1 GeV)^5, never zero')
ch, la = check.forms('chiral'), check.forms('lattice'); F5 = ([np.diag([19.7, 19.7])]*2, [np.diag([6.7, 6.7])]*2, 0, None, sum(Q[k] for k in Q if 'C.10' in k)); F5 = (*F5[:4], F5[4]*np.array([[1, -1], [-1, 1]]))
g5 = total(F5, True)
RR = (.01, 1, 21, 400); xs = [least(g5, 1., 1/r, 14)[1] for r in RR]
for r in RR:                                                            # the minima are narrow, so try every other ratio's best point too
    f = jax.jit(jax.value_and_grad(lambda q: jnp.log(g5(q, 1., 1/r)))); v = []
    for x0 in xs + [rng.normal(size=42) for _ in range(6)]:
        for _ in range(3): x0 = (s_ := minimize(lambda q: [np.asarray(t, float) for t in f(q)], x0, jac=True, method='BFGS', options=dict(maxiter=500, gtol=1e-7))).x
        v.append((float(np.exp(s_.fun)), float(jnp.linalg.norm(ops(jnp.array(x0), 1., 1/r)[2]))))
    print('   M_X\'/M_X = %-5.3g least rate found %.2e, with |N11| = %.1e K1' % (r**.5, *min(v)))
print('C. X\' alone: explicit matrices a=e3, dc1=d3, dc2=d2 give every operator zero')
x = np.zeros(42); e1, e2, a = np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))[0].T
z = np.concatenate([a, E3[2], E3[1], *np.linalg.qr(rng.normal(size=(3, 3)))[0][:2], e1, e2]); x = np.r_[z.real, z.imag]
o = ops(jnp.array(x), 0., 1.); print('   largest coefficient %.0e K2' % max(float(jnp.max(jnp.abs(jnp.array(t)))) for t in o))
print('D. total rate, all channels: longest lifetime at fixed M_X, and in units of the lighter mass')
for nm, F in (('chiral', ch), ('lattice', la)):
    g = total(F, False)
    for r in (1, .25, .01, 1e-4):
        m = least(g, 1., 1/r)[0]; t = check.life(m); print('   %-7s M_X\'/M_X = %-5.3g %.2e yr at M_X = 1e16 GeV; %.1e yr if the lighter one is at 1e16' % (nm, r**.5, t, t/min(r, 1)**2))
