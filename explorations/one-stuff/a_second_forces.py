"""D260, A-SECOND.md. Linear physics of four 'photons' A^a_mu with every rotation-, parity- and time-even quadratic form (10 numbers):
L = 1/2[c1 a.a + 2c2 a.v + c3 v.v + c4 w.w + 2c5 w.o + c6 o.o + c7 th^2 + c8 sig^2 + c9 chi^2 + c10 tau^2] + A_{a mu} T^{a mu}.
a_i=T^0_0i, w=curl part of T^0, (th,sig,o)=trace/sym/antisym of T^i_0j, (chi,tau,v)=same for dual of T^i_jk.
Forces are normalised to teleparallel gravity (TEGR), which must reproduce Einstein. All at wave vector q=(0,0,1)."""
import numpy as np
eps = np.zeros((3, 3, 3)); eta = np.diag([1., -1, -1, -1])
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): eps[i, j, k] = 1; eps[i, k, j] = -1
def T_of(A, w=0., q=(0, 0, 1.)):                              # A[a,mu] exp(i q.x - i w t)
    d = 1j*np.array([-w, *q]); return np.einsum('m,an->amn', d, A)-np.einsum('n,am->amn', d, A)
def irreps(T):
    a = T[0, 0, 1:]; w = .5*np.einsum('ijk,jk->i', eps, T[0, 1:, 1:]); V = T[1:, 0, 1:]; W = .5*np.einsum('ijk,ajk->ai', eps, T[1:, 1:, 1:])
    f = lambda M: (np.array([np.trace(M)]), (.5*(M+M.T)-np.eye(3)*np.trace(M)/3).ravel(), .5*np.einsum('ijk,jk->i', eps, M))
    th, s, o = f(V); chi, tau, v = f(W); return dict(a=a, w=w, th=th, s=s, o=o, chi=chi, tau=tau, v=v)
terms = [('a', 'a'), ('a', 'v'), ('v', 'v'), ('w', 'w'), ('w', 'o'), ('o', 'o'), ('th', 'th'), ('s', 's'), ('chi', 'chi'), ('tau', 'tau')]
def forms(w):                                                 # list of 16x16 hermitian matrices, one per coefficient
    base = [irreps(T_of(np.eye(16)[n].reshape(4, 4), w)) for n in range(16)]
    out = []
    for x, y in terms:
        X = np.array([b[x] for b in base]); Y = np.array([b[y] for b in base]); M = X.conj()@Y.T; out.append(M if x == y else M+M.conj().T)
    return out
F0 = forms(0.); Fp = forms(1.); Fm = forms(-1.)
def tegr(x1=.25, x2=.5, x3=-1.):                                                   # project the TEGR Lagrangian on the 10 terms
    rng = np.random.default_rng(0); rows, rhs = [], []
    for _ in range(40):
        T = rng.normal(size=(4, 4, 4)); T = T-T.transpose(0, 2, 1); r = irreps(T); rows.append([.5*(r[x]@r[y])*(1 if x == y else 2) for x, y in terms])
        Tl = np.einsum('ab,bmn->amn', eta, T); up = np.einsum('mr,ns,ars->amn', eta, eta, Tl); up = np.einsum('ab,bmn->amn', eta, up)
        tr = np.einsum('mmn->n', T)
        rhs.append(x1*np.sum(Tl*up)+x2*np.einsum('amn,nma->', Tl, up)+x3*np.einsum('m,mn,n->', tr, eta, tr))
    c, res, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None); assert res.sum() < 1e-20; return c
quad = lambda c, F: sum(x*f for x, f in zip(c, F))
def energy_form(c):                                           # H on the constraint surface: 8 transverse A, 8 transverse pi
    # L(w)= w^2 K + w N + V, sampled at w=0,1,-1
    V = quad(c, F0); P, M = quad(c, Fp), quad(c, Fm); K = (P+M)/2-V; N = (P-M)/2
    idx = [4*a+m for a in range(4) for m in (1, 2, 3)]; tr = [4*a+m for a in range(4) for m in (1, 2)]
    K, V = K[np.ix_(idx, idx)], V[np.ix_(idx, idx)]; N = N[np.ix_(idx, idx)]   # L = 1/2(Ad K Ad) + i-type cross term + 1/2 A V A
    if abs(np.linalg.eigvalsh(K)).min() < 1e-9: return None
    Ki = np.linalg.inv(K); s = [i for i, n in enumerate(idx) if n in tr]       # Ad = -i w A, so w N -> Ad* (iN') A
    B = 1j*N; H = np.block([[Ki, -Ki@B], [-(Ki@B).conj().T, B.conj().T@Ki@B-V]]); t = s+[12+i for i in s]
    return H[np.ix_(t, t)]
def src(T): return (eta@np.array(T, float)).ravel()
Z = np.zeros((4, 4)); rho = Z.copy(); rho[0, 0] = 1; cur = Z.copy(); cur[0, 1] = cur[1, 0] = 1; light = rho.copy(); light[1, 1] = 1
def resp(c, J1, J2):
    M = quad(c, F0); x = np.linalg.pinv(M, rcond=1e-10)@src(J2); assert np.abs(M@x-src(J2)).max() < 1e-6; return (src(J1)@x).real
g = tegr(); print('TEGR coefficients', dict(zip(['c%d' % i for i in range(1, 11)], g.round(3))))
g0, j0 = resp(g, rho, rho), resp(g, cur, cur)
def report(c): m = resp(c, rho, rho); return m/g0, resp(c, cur, cur)/j0, resp(c, light, rho)/m-1
print('TEGR: mass force, current force, gamma =', np.round(report(g), 6), ' raw signs', np.sign([g0, j0]))
if __name__ == '__main__':
    lab = 'four ordinary photons, all positive energy'
    c = np.array([1, 0, -2, -1, 0, 2, 1/3, 1, -1/3, -1.]); H = energy_form(c); print(lab, 'min energy eigenvalue', np.linalg.eigvalsh(H).min().round(4), 'mass, current, gamma', np.round(report(c), 4))
    rng = np.random.default_rng(1)
    for scale in (.03, .3, 3.):
        n = nb = att = cur_ok = both = near = 0; gam = []
        while n < 20000:
            n += 1; c = g+scale*rng.normal(size=10); H = energy_form(c)
            if H is None or np.linalg.eigvalsh(H).min() < 1e-9: continue
            nb += 1; m, j, ga = report(c); att += m > 0; cur_ok += j > 0; both += m > 0 and j > 0; gam += [ga] if m > 0 else []
        print(f'spread {scale}: stable vacua {nb}/{n}; energies attract {att}; Einstein-sign currents {cur_ok}; both {both}; gamma 5-50-95% {np.round(np.percentile(gam, [5, 50, 95]), 3) if gam else None}')
    for d in (.2, -.2): c = g.copy(); c[0] += d; print(f'TEGR + {d} a^2 (aether type): mass, current, gamma', np.round(report(c), 4))
    neg = tot = 0
    for _ in range(4000):                                     # Lorentz-invariant quadratic forms (new general relativity), all momenta free
        H = energy_form(tegr(*rng.normal(size=3)))
        if H is not None: tot += 1; neg += np.linalg.eigvalsh(H).min() < -1e-9
    print(f'Lorentz-invariant forms with 12 free momenta: {neg}/{tot} have negative-energy waves')
    while True:
        c = g+.1*rng.normal(size=10); H = energy_form(c)
        if H is not None and np.linalg.eigvalsh(H).min() > 1e-6: break
    J = np.block([[np.zeros((8, 8)), np.eye(8)], [-np.eye(8), np.zeros((8, 8))]]); w = np.linalg.eigvals(J@H)
    print('one stable example: speeds', np.sort(abs(w.imag))[::2].round(3), 'growth', abs(w.real).max().round(9), 'mass, current, gamma', np.round(report(c), 3))
