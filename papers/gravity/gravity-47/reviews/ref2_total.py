#!/usr/bin/env python3
"""Referee 2: least total tree-level proton rate over all flavour matrices, written from the sources, not from check.py.
Rates: arXiv:2605.17525 eqs. (B.1-2), (C.9-10), (D.2), (D.4), and arXiv:2111.01608 eq. (2) with table VIII.
Search: unitary matrices exp(iH), L-BFGS on log(rate) with automatic gradients (jax), Haar-random starts.
Run: python3 ref2_total.py"""
import os; os.environ.update(OMP_NUM_THREADS='1', XLA_FLAGS='--xla_cpu_multi_thread_eigen=false', JAX_PLATFORMS='cpu')
import numpy as np, jax, jax.numpy as jnp, sys, time
from scipy.optimize import minimize
from scipy.stats import unitary_group
from multiprocessing import get_context
jax.config.update('jax_enable_x64', True)
P = np.pi; HB = 6.582119569e-25; YR = 3.15576e7; mp, mn = .938272, .939565
Wo = (.22517, .04189, .003763, 1.154)                      # sines and phase, as quoted in the paper from the PDG
def ckm(s12, s23, s13, d):
    c12, c23, c13 = [np.sqrt(1 - s*s) for s in (s12, s23, s13)]
    R = lambda i, j, c, s: np.array([[c if a == b and a in (i, j) else (1. if a == b else (s if (a, b) == (i, j) else (-s.conjugate() if (a, b) == (j, i) else 0))) for b in range(3)] for a in range(3)], complex)
    return R(1, 2, c23, complex(s23)) @ R(0, 2, c13, s13*np.exp(-1j*d)) @ R(0, 1, c12, complex(s12))
V = ckm(*Wo)
# --- widths in (0.1 GeV)^5 |C|^2. A charged-lepton entry (A, B) means A(|LR|^2+|RL|^2) + 2B Re(LR RL*).
# A neutrino entry (p, q, x, y) means p|dsu|^2 + q|sud|^2 + x Re(dsu sud*) + y Im(dsu sud*).
D2 = dict(pi=[(19.7, -.0013), (19.4, -.26)], eta=[(.095, 4.8e-4), (.12, .097)], K=[(6.7, .0078), (6.5, 1.56)], nupi=39.24, nuK=(.73, 11.3, -5.76, 0), n_nuK=(3.03, 11.24, 11.67, 0))
B3 = dict(d=[[(2.52, .002), (.42, 1.31e-4), (.0043, -2.19e-6)], [(2.24, .318), (.39, .024), (.0027, -3.52e-4)]],
          s=[[(.049, 1.31e-4), (.0083, -4.25e-5)], [(.033, .014), (.0074, -.0054)]], n11=3.495 + .008, nu=[(.137, .135, .2, 0), (.019, .075, -.037, 0)])
C3 = dict(d=[[(3.34, .0026), (.42, 1.31e-4), (.0043, -2.19e-6)], [(2.96, .46), (.39, .024), (.0027, -3.52e-4)]],
          s=[[(.11, 4.16e-4), (.053, 2.9e-4)], [(.052, .024), (.01, -.004)]], n11=5.153 + .008, nu=[(.136, .277, .23, .026), (.02, .152, -.061, -.013)])
def lattice2():
    """Two-body rates from table VIII, W0 and W1 at Q^2=0 (e, nu) and -m_mu^2 (mu), exact two-body kinematics."""
    def ch(m, mm, ml, w0, w1):                             # amplitude v-bar (W0 P - i qslash/m W1 P) u, so L <- W0 L + (ml/m) W1 R
        E = (m*m + ml*ml - mm*mm)/2/m; q = np.sqrt(E*E - ml*ml); f = q/(8*P*m*m)*1e5; e = ml/m
        A, B = w0, -e*w1                                    # 2111.01608, W_L = c1 W0 - (ml/m) c2 W1, and rate ~ A - (ml/E) B
        # |M|^2 = 1/2 sum: (|L|^2+|R|^2) m E - 2 m ml Re(L R*) ; L = A c1 + B c2, R = A c2 + B c1
        return f*(m*E*(A*A + B*B) - 2*m*ml*A*B), f*(2*m*E*A*B - m*ml*(A*A + B*B))
    o = {}; r2 = np.sqrt(2)
    o['pi'] = [ch(mp, .134977, .000511, -.159/r2, .169/r2), ch(mp, .134977, .105658, -.161/r2, .170/r2)]
    o['K'] = [ch(mp, .497611, .000511, .0854, -.0258), ch(mp, .497611, .105658, .0860, -.0259)]
    nu = lambda m, mm: ch(m, mm, 0., 1., 0.)[0]
    o['nupi'] = nu(mp, .13957)*.159**2; g = nu(mp, .493677)
    a, b = -.0398, -.109                                   # <K+|(us)_L d_R>, <K+|(ud)_L s_R>; (su) = -(us) in dsu
    o['nuK'] = (g*a*a, g*b*b, -2*g*a*b, 0)
    g = nu(mn, .497611); a, b = -.0443, -.109              # isospin: <K0|(us)d|n> = -<K+|(ds)u|p>...
    o['n_nuK'] = (g*a*a, g*b*b, 2*g*a*b, 0); o['eta'] = D2['eta']; return o
def build(two, three, f3=1.):
    T = D2 if two == 'chiral' else lattice2(); S = dict(B=B3, C=C3)[three]
    s = lambda L: np.sum(np.array(L), 0)
    return dict(d=np.array([np.array(T['pi'][l]) + np.array(T['eta'][l]) + f3*s(S['d'][l]) for l in (0, 1)]), s=np.array([np.array(T['K'][l]) + f3*s(S['s'][l]) for l in (0, 1)]),
                n11=T['nupi'] + f3*S['n11'], nu=np.array(T['nuK']) + f3*s(S['nu']), nu3=f3*s(S['nu']), n_nuK=np.array(T['n_nuK']), nu2=np.array(T['nuK']))
def coeffs(Us, k2, VV):
    """Everything in the basis of the light down quarks. u_i = conj(V_ui), so <u|d_i> = V_ui."""
    a = Us[0][:, 0]; dc = Us[1]; ec = Us[2]; e = Us[3]; u = jnp.conj(VV[0]); D = jnp.eye(3); br = lambda x, y: jnp.vdot(x, y)
    LR = [[br(a, u)*br(dc[:, b], e[:, l]) + k2*br(dc[:, b], u)*br(a, e[:, l]) for l in (0, 1)] for b in (0, 1)]
    RL = [[br(a, u)*br(ec[:, l], D[b]) + br(a, D[b])*br(ec[:, l], u) for l in (0, 1)] for b in (0, 1)]
    N = lambda i, j: br(a, D[i])*jnp.conj(dc[:, j]) + k2*br(dc[:, j], D[i])*jnp.conj(a)
    return LR, RL, N(0, 0), N(0, 1), N(1, 0)
def qf(f, x, y): z = jnp.sum(x*jnp.conj(y)); return f[0]*jnp.sum(abs(x)**2) + f[1]*jnp.sum(abs(y)**2) + f[2]*z.real + f[3]*z.imag
def total(Us, k2, F, VV, parts=False):
    LR, RL, n11, n12, n21 = coeffs(Us, k2, VV); g = [F['d'], F['s']]; t = 0.
    for b in (0, 1):
        for l in (0, 1): p, q = LR[b][l], RL[b][l]; t += g[b][l][0]*(abs(p)**2 + abs(q)**2) + 2*g[b][l][1]*(p*jnp.conj(q)).real
    G = t + F['n11']*jnp.sum(abs(n11)**2) + qf(F['nu'], -n12, n21)
    if parts: return dict(total=G, charged=t, nuK=qf(F['nu2'], -n12, n21), nuKpi=qf(F['nu3'], -n12, n21), n_nuK0=qf(F['n_nuK'], -n12, n21), N12=jnp.linalg.norm(n12), N21=jnp.linalg.norm(n21))
    return G
def umat(x):
    x = x.reshape(4, 3, 3); A = jnp.tril(x) + jnp.swapaxes(jnp.tril(x, -1), 1, 2); B = jnp.triu(x, 1); H = A + 1j*(B - jnp.swapaxes(B, 1, 2)); return jax.vmap(jax.scipy.linalg.expm)(1j*H)
def search(args):
    two, three, k2, f3, vub, starts, seed = args; F = build(two, three, f3); VV = jnp.array(ckm(Wo[0], Wo[1], Wo[2]*vub, Wo[3])); rs = np.random.RandomState(seed)
    f = jax.jit(jax.value_and_grad(lambda x, U0: jnp.log(total(jnp.einsum('nij,njk->nik', U0, umat(x)), k2, F, VV))))
    best = []
    for _ in range(starts):
        U0 = unitary_group.rvs(3, size=4, random_state=rs); last = 9
        for it in range(12):                               # restart at the current point so that exp stays near the identity
            s = minimize(lambda x: [np.asarray(v, float) for v in f(x, U0)], np.zeros(36), jac=True, method='L-BFGS-B', options=dict(maxiter=600, maxcor=30, ftol=1e-13, gtol=1e-9))
            U0 = np.einsum('nij,njk->nik', U0, np.asarray(umat(jnp.array(s.x))))
            if last - s.fun < 1e-6: break
            last = s.fun
        best.append((s.fun, U0))
    best.sort(key=lambda t: t[0]); pr = {k: float(v) for k, v in total(jnp.array(best[0][1]), k2, F, VV, True).items()}
    return args, [float(np.exp(b[0])) for b in best], pr, best[0][1]
def life(G, aG=1/40, AR=2.7, M=1e16): return HB/(G*1e-5*(4*P*aG*AR/M**2)**2)/YR
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 24; t0 = time.time()
    print('two-body widths, chiral (2605.17525) against lattice (2111.01608, own kinematics):')
    L = lattice2()
    for k in ('pi', 'K', 'nupi', 'nuK', 'n_nuK'): print('  %-6s' % k, np.round(D2[k], 4).tolist(), np.round(L[k], 4).tolist())
    for three in 'BC':
        f = build('chiral', three)['nu3']; print('  nu K pi form %s on (dsu, sud), eigenvalues' % three, np.round(np.linalg.eigvalsh(np.array([[f[0], (f[2] + 1j*f[3])/2], [(f[2] - 1j*f[3])/2, f[1]]])), 4))
    jobs = [(h, 'C', k, 1., 1., n, 7) for h in ('chiral', 'lattice') for k in (0., 1., 1/4, 1/9, 1/16)] + [('chiral', 'B', k, 1., 1., n, 8) for k in (0., 1.)] + [('chiral', 'C', 1., f, 1., n, 9) for f in (.3, 3.)] + [('chiral', 'C', k, 1., .5, n, 10) for k in (0., 1.)]
    with get_context('spawn').Pool(4) as p:
        for (h, w, k, f3, vb, *_), g, pr, U in p.imap(search, jobs, chunksize=1):
            near = sum(x < 1.05*g[0] for x in g)
            print('%-7s 3-body %s x%.1f V_ub x%.1f  M\'/M=%-4s least %.3e (%d of %d starts within 5%%)  tau %.2e yr  x alpha^2 %.2e | nuKpi share %.2f, n>nuK0/total %.1f, N12 %.1e N21 %.1e' % (
                h, w, f3, vb, '%.0f' % k**-.5 if k else 'inf', g[0], near, len(g), life(g[0]), life(g[0])/1600, pr['nuKpi']/pr['total'], pr['n_nuK0']/pr['total'], pr['N12'], pr['N21']), flush=True)
    print('%.0f s' % (time.time() - t0))
