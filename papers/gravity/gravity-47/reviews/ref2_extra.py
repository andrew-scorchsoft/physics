#!/usr/bin/env python3
"""Referee 2, extra checks built on ref2_total.py: X' lighter than X, the 2005 paper's own inputs, what is left at the best
points, how an X'-independent toy loop acts there, and positivity of the nu K pi form mode by mode. Run: python3 ref2_extra.py"""
import ref2_total as R, numpy as np, jax.numpy as jnp
from multiprocessing import get_context
def dfp_build(*_):
    """hep-ph/0410198 eqs. (6)-(8): D=.81, F=.44, m_B=1.15, neutrino and charged widths, common factor dropped."""
    D, F, x = .81, .44, .9383/1.15; ps = lambda m: (1 - (m/.9383)**2)**2; kp, kK = ps(.13957)*(1 + D + F)**2, ps(.4976)*(1 + x*(D - F))**2
    A, B = 2*x*D/3, 1 + x*(D + 3*F)/3; g = ps(.49368); ke = ps(.5479)*(1 + D - 3*F)**2/6; z = np.zeros((2, 2)); d = z.copy(); s = z.copy(); d[:, 0] = kp/2 + ke; s[:, 0] = kK
    q = np.array((g*A*A, g*B*B, -2*g*A*B, 0)); return dict(d=d, s=s, n11=kp, nu=q, nu3=0*q, nu2=q, n_nuK=0*q)
def topZ():
    """A factorised top loop on the quark doublets: u and d_i -> (1 - k t t^+) times them, k = 0.05. Same search, X'=X, chiral set."""
    import jax
    F = R.build('chiral', 'C'); t = np.conj(R.V[2]); Z = np.eye(3) - .05*np.outer(t, t.conj()); u = Z @ np.conj(R.V[0]); D = Z.T            # rows of D are Z d_i
    def G(Us):
        a, dc, ec, e = Us[0][:, 0], Us[1], Us[2], Us[3]; br = jnp.vdot; g = [F['d'], F['s']]; tot = 0.
        for b in (0, 1):
            for l in (0, 1):
                p = br(a, u)*br(dc[:, b], e[:, l]) + br(dc[:, b], u)*br(a, e[:, l]); q = br(a, u)*br(ec[:, l], D[b]) + br(a, D[b])*br(ec[:, l], u)
                tot += g[b][l][0]*(abs(p)**2 + abs(q)**2) + 2*g[b][l][1]*(p*jnp.conj(q)).real
        N = lambda i, j: br(a, D[i])*jnp.conj(dc[:, j]) + br(dc[:, j], D[i])*jnp.conj(a)
        return tot + F['n11']*jnp.sum(abs(N(0, 0))**2) + R.qf(F['nu'], -N(0, 1), N(1, 0))
    _, g0, _, U = R.search(('chiral', 'C', 1., 1., 1., 6, 3)); fixed = float(G(jnp.array(U)))
    f = jax.jit(jax.value_and_grad(lambda x, U0: jnp.log(G(jnp.einsum('nij,njk->nik', U0, R.umat(x)))))); U0 = U
    for _ in range(6):
        s = R.minimize(lambda x: [np.asarray(v, float) for v in f(x, U0)], np.zeros(36), jac=True, method='L-BFGS-B', options=dict(maxiter=600, maxcor=30, ftol=1e-13)); U0 = np.einsum('nij,njk->nik', U0, np.asarray(R.umat(jnp.array(s.x))))
    return g0[0], fixed, float(np.exp(s.fun))
def dfp(seed):
    keep = R.build; R.build = dfp_build
    try: _, g, _, U = R.search(('chiral', 'C', 0., 1., 1., 6, seed))
    finally: R.build = keep
    return g[0], 2*dfp_build()['s'][0, 0]*abs(R.V[0, 2])**2
if __name__ == '__main__':
    for S, n in ((R.B3, 'B'), (R.C3, 'C')):
        for m, f in zip(('pi+K0', 'pi0K+'), S['nu']): print('app', n, m, 'det of form %.4f (positive = definite)' % (f[0]*f[1] - (f[2]**2 + f[3]**2)/4))
    with get_context('spawn').Pool(4) as p:
        g = p.map(dfp, (1, 2, 3)); print('2005 inputs, X alone: case (c) / least rate = %.3f (eta included)' % (g[0][1]/min(x[0] for x in g)))
        print('6.0e39 -> %.2e with alpha .01257 and factor 2.7' % (6e39/(.01257/.003*2.7/1.43)**2))
        z = p.apply(topZ); print('top loop on doublets, k = 0.05: least rate %.2e; same matrices with the loop %.2e; re-minimised with the loop %.2e' % z)
        jobs = [(h, 'C', k, 1., 1., 12, 5) for h in ('chiral', 'lattice') for k in (0., 1., 2., 4., 16., 100.)]
        for (h, _, k, *_), g, pr, U in p.imap(R.search, jobs, chunksize=1):
            LR, RL, n11, n12, n21 = R.coeffs(jnp.array(U), k, R.V); a = lambda q: np.max(np.abs(np.array(q)))
            print('%-7s M\'/M=%-4s least %.3e tau(M_X=1e16) %.2e yr; if the LIGHTER boson is at 1e16: %.2e | largest c(e,dc) %.1e c(ec,d) %.1e N11 %.1e N12 %.1e N21 %.1e' % (
                h, '%.2f' % k**-.5 if k else 'inf', g[0], R.life(g[0]), R.life(g[0]/max(k, 1)**2), a(LR), a(RL), a(n11), pr['N12'], pr['N21']), flush=True)
