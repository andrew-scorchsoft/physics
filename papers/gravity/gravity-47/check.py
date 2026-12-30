#!/usr/bin/env python3
"""Every number in Gravity 47, from one script. Needs numpy and scipy. Run: python3 check.py
The sections are independent and run side by side, one per core. The output is printed in order.

Notation.  a = first column of U_C, u = first column of U, d[i], dc[i], e[i], ec[i] = columns of D, D_C, E, E_C.
K1 = g^2/M_X^2, K2 = g^2/M_X'^2, r = K1/K2 = (M_X'/M_X)^2.  All rates use the two-spinor operators
C (q q)(q l) with C = K x (flavour factor), so Gamma = m/(32 pi) (1-M^2/m^2)^2 |C W|^2 as in arXiv:2111.01608 eq. (2)."""
import os; os.environ["OMP_NUM_THREADS"] = "1"                          # one thread each, as the sections run in parallel
import io, contextlib, multiprocessing as mp_
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.integrate import quad
rng = np.random.default_rng(47)                                         # reseeded in every section
def head(s): print('== ' + s)

# ---------------------------------------------------------------- inputs
s12, s13, s23, dl = .22517, .003763, .04189, 1.154                     # PDG 2026 CKM review, eq. (12.28)
c12, c13, c23 = [np.sqrt(1 - s*s) for s in (s12, s13, s23)]; ph = np.exp(1j*dl)
V = np.array([[c12*c13, s12*c13, s13/ph], [-s12*c23 - c12*s23*s13*ph, c12*c23 - s12*s23*s13*ph, s23*c13],
              [s12*s23 - c12*c23*s13*ph, -c12*s23 - s12*c23*s13*ph, c23*c13]])
# |W0| in GeV^2, continuum, Q^2=0, (ud)_L q_R type, 2111.01608 table VIII; parity gives the R,L ones
W = dict(pi=.159, K0=.0854, usd=.0398, uds=.109, dsu=.0443)
W1 = dict(pi=.170, K0=.0259)                                            # at the muon point
errW = dict(uds=np.hypot(np.hypot(.010, .008), .014)/.109, usd=np.hypot(np.hypot(.0031, .0020), .0052)/.0398)
LIM = {'p>e+pi0': 24e33, 'p>mu+pi0': 16e33, 'n>e+pi-': 5.3e33, 'n>mu+pi-': 3.5e33, 'p>e+K0': 1.0e33, 'p>mu+K0': 4.5e33,
       'p>nu pi+': .39e33, 'n>nu pi0': 1.1e33, 'p>nu K+': 5.9e33, 'n>nu K0': .78e33}      # years, PDG 2026
mp, mn, mpi0, mpi, mKp, mK0, mKst = .93827, .93957, .13498, .13957, .49368, .49761, .8917
alphaG, ARG = 1/40, 2.7                                                 # unified coupling; running factor (see below)
hbar, yr = 6.582e-25, 3.156e7
H = lambda A, B: A.conj().T @ B

# ---------------------------------------------------------------- amplitudes
def coeffs(UC, DC, EC, U, D, E, N, K1, K2):
    au, a_d, dc_u, a_e = H(UC, U)[0, 0], H(UC, D)[0], H(DC, U)[:, 0], H(UC, E)[0]
    C1 = K1*au*H(DC, E) + K2*np.outer(dc_u, a_e)                        # c(e_alpha, d^c_beta)  -> [beta, alpha]
    C2 = K1*(au*H(EC, D) + np.outer(H(EC, U)[:, 0], a_d))               # c(e^c_alpha, d_beta)  -> [alpha, beta]
    dcn, dcd, an = H(DC, N), H(DC, D), H(UC, N)[0]
    Nu = lambda al, be: K1*a_d[al]*dcn[be] + K2*dcd[be, al]*an          # c(nu_l, d_alpha, d^c_beta), vector in l
    return C1, C2, Nu
def amps(M, K1, K2, w=W):
    """Hadronic amplitudes (GeV^2) as vectors; the rate is the sum of |.|^2 times phase space."""
    C1, C2, Nu = coeffs(*M, K1, K2); o = {}
    for i, l in enumerate(('e+', 'mu+')):
        pi = w['pi']*np.array([C1[0, i], C2[i, 0]])
        o['p>%spi0' % l] = pi/np.sqrt(2); o['n>%spi-' % l] = pi; o['p>%sK0' % l] = w['K0']*np.array([C1[1, i], C2[i, 1]])
    o['p>nu pi+'] = w['pi']*Nu(0, 0); o['n>nu pi0'] = o['p>nu pi+']/np.sqrt(2)
    o['p>nu K+'] = w['usd']*Nu(0, 1) + w['uds']*Nu(1, 0)
    o['n>nu K0'] = w['dsu']*Nu(0, 1) - w['uds']*Nu(1, 0)
    return o
size = lambda v: np.linalg.norm(v)
def rate(ch, A, M):                                                     # GeV; A = amplitude in units K1 = 1
    m, mm = (mp if ch[0] == 'p' else mn), {'pi0': mpi0, 'pi-': mpi, 'pi+': mpi, 'K0': mK0, 'K+': mKp}[ch.split('+', 1)[-1] if '+' in ch[:5] else ch.split()[-1]]
    return m/(32*np.pi)*(1 - mm**2/m**2)**2*(4*np.pi*alphaG*ARG/M**2)**2*A**2
tau = lambda ch, A, M: hbar/rate(ch, A, M)/yr
reach = lambda ch, A: 1e16*(LIM[ch]/tau(ch, A, 1e16))**.25
PROTON = [c for c in LIM if c[0] == 'p']
SIX = ['p>e+pi0', 'p>mu+pi0', 'p>e+K0', 'p>mu+K0', 'p>nu K+', 'n>nu K0']

def complete(**cols):
    """Unitary matrix with the given columns (keys c0, c1, c2) and the rest filled in at random."""
    M = np.zeros((3, 3), complex); pos = [int(k[1]) for k in cols]; vs = list(cols.values())
    Q, _ = np.linalg.qr(np.array(vs + [rng.normal(size=3) + 1j*rng.normal(size=3) for _ in range(3 - len(vs))]).T)
    for p, v in zip(pos, vs): M[:, p] = v/np.linalg.norm(v)
    for j, f in enumerate([i for i in range(3) if i not in pos]): M[:, f] = Q[:, len(vs) + j]
    return M
unit = lambda v: v/np.linalg.norm(v)
rand_u = lambda: complete(c0=unit(rng.normal(size=3) + 1j*rng.normal(size=3)))
U = np.eye(3, dtype=complex); D = V.copy(); u, d1, d2, d3 = U[:, 0], *D.T
perp = lambda x, y: unit(np.cross(x, y).conj())
a_hide = perp(u, d1); y = np.vdot(a_hide, d2)

def hidden(r, w=W, ch='p'):
    """Matrices with every channel zero except n>nu K0 (ch='p') or except p>nu K+ (ch='n')."""
    ratio = -w['uds']/w['usd'] if ch == 'p' else w['uds']/w['dsu']
    z = ratio*(1 + r)*y                                                 # <dc2,d1>, fixed by the kaon condition
    if abs(z) > 1: raise ValueError('outside the window')
    dc2 = np.conj(z)*d1 + np.sqrt(1 - abs(z)**2)*perp(a_hide, d1)
    return (complete(c0=a_hide), complete(c0=a_hide, c1=dc2), complete(c2=u), U, D, complete(c2=a_hide), rand_u()), z
def unitary(x): Q, Rr = np.linalg.qr((x[:9] + 1j*x[9:18]).reshape(3, 3)); return Q*(np.diag(Rr)/abs(np.diag(Rr)))
def mats(x): return tuple(unitary(x[18*i:18*i + 18]) for i in range(3)) + (U, np.diag(np.exp(1j*x[72:75])) @ V @ np.diag(np.exp(1j*np.r_[x[75:77], 0])), unitary(x[54:72]), np.eye(3))
pack = lambda M: np.r_[tuple(np.r_[m.real.ravel(), m.imag.ravel()] for m in (M[0], M[1], M[2], M[5])) + (np.zeros(5),)]
def vec(o, chans): v = np.concatenate([o[c] for c in chans]); return np.r_[v.real, v.imag]
CH = ['p>e+pi0', 'p>mu+pi0', 'p>e+K0', 'p>mu+K0', 'p>nu pi+', 'p>nu K+', 'n>nu K0']
def near(r):
    a = a_hide*np.exp(-1j*np.angle(np.vdot(d3, a_hide))); e_ = np.vdot(d2, a); dc1 = unit(d3 - r*e_*d2); dc2 = unit(d2 - dc1*np.vdot(dc1, d2))
    return (complete(c0=a), complete(c0=dc1, c1=dc2), complete(c2=u), U, D, complete(c2=a), np.eye(3)), abs(e_)
ps = lambda m, mm: (1 - mm**2/m**2)**2
I = np.eye(3, dtype=complex); R = W['uds']/W['usd']
def others(M, r, keep): o = amps(M, 1., 1/r if r else 0.); return max(size(v) for c, v in o.items() if c not in keep)

# ---------------------------------------------------------------- the same amplitudes for many matrices at once, for the searches
EYE, ub = np.eye(3), V[0].conj()                                        # here d_i are the unit vectors, so u has components V_ui^*
dot = lambda p, q: np.sum(p.conj()*q, -1)
def one(x): v = x[..., :3] + 1j*x[..., 3:]; return v/np.linalg.norm(v, axis=-1, keepdims=True)
def two(x): a = one(x[..., :6]); w_ = x[..., 6:9] + 1j*x[..., 9:]; w_ = w_ - a*dot(a, w_)[..., None]; return a, w_/np.linalg.norm(w_, axis=-1, keepdims=True)
def fast(x, k2, up=ub):
    """x has shape (m, 42): a, then two vectors each of dc, ec and e. Returns c(e,dc)[lepton][quark], c(ec,d)[lepton][quark], N11, N12, N21."""
    a, dc, ec, e = one(x[:, :6]), two(x[:, 6:18]), two(x[:, 18:30]), two(x[:, 30:]); t = dot(a, up)
    C1 = [[t*dot(dc[b], e[l]) + k2*dot(dc[b], up)*dot(a, e[l]) for b in (0, 1)] for l in (0, 1)]
    C2 = [[t*ec[l][:, b].conj() + a[:, b].conj()*dot(ec[l], up) for b in (0, 1)] for l in (0, 1)]
    return C1, C2, *nus(a, dc, k2)
def nus(a, dc, k2): return [a[:, i, None].conj()*dc[j].conj() + k2*dc[j][:, i, None].conj()*a.conj() for i, j in ((0, 0), (0, 1), (1, 0))]
def famps(x, k2, w=W):
    C1, C2, n11, n12, n21 = fast(x, k2); o = {}
    for i, l in enumerate(('e+', 'mu+')):
        o['n>%spi-' % l] = pi = w['pi']*np.stack([C1[i][0], C2[i][0]], 1); o['p>%spi0' % l] = pi/np.sqrt(2); o['p>%sK0' % l] = w['K0']*np.stack([C1[i][1], C2[i][1]], 1)
    o['p>nu pi+'] = w['pi']*n11; o['n>nu pi0'] = o['p>nu pi+']/np.sqrt(2); o['p>nu K+'] = w['usd']*n12 + w['uds']*n21; o['n>nu K0'] = w['dsu']*n12 - w['uds']*n21
    return o
def fvec(o, chans): v = np.concatenate([o[c] for c in chans], 1); return np.concatenate([v.real, v.imag], 1)
def lsq(g, x, n, tol=1e-13):
    """Least squares with a central-difference Jacobian taken in one batch. g maps (m, k) to (m, residuals)."""
    h = 1e-6*np.eye(len(x)); return least_squares(lambda q: g(q[None])[0], x, jac=lambda q: ((g(q + h) - g(q - h))/2e-6).T, max_nfev=n, xtol=tol, ftol=tol, gtol=1e-15)
def flat(M):
    c = lambda v: np.r_[(D.conj().T @ v).real, (D.conj().T @ v).imag]; return np.r_[c(M[0][:, 0]), c(M[1][:, 0]), c(M[1][:, 1]), c(M[2][:, 0]), c(M[2][:, 1]), c(M[5][:, 0]), c(M[5][:, 1])]

def sec1():
    head('1. Size and sign of the two boson terms, from explicit SO(10) generators')
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]).astype(complex)]
    def kron(L):
        x = np.eye(1)
        for m in L: x = np.kron(x, m)
        return x
    G = [kron([s[2]]*k + [q] + [np.eye(2)]*(4 - k)) for k in range(5) for q in s[:2]]
    chi = np.linalg.multi_dot(G)*(-1j)**5; idx = np.where(chi.diagonal().real > 0)[0]
    T = lambda i, j: (-.5j*G[i] @ G[j])[np.ix_(idx, idx)]/np.sqrt(2)        # normalised so that a 5 of SU(5) has trace 1/2
    w = np.array([(T(2*k, 2*k + 1)*np.sqrt(2)).diagonal().real for k in range(5)]).T
    tL, tR, BL = (w[:, 3] - w[:, 4])/2, (w[:, 3] + w[:, 4])/2, 2/3*w[:, :3].sum(1)
    if not np.isclose(BL[abs(tL) > .1], -1).any(): BL = -BL
    Yh = tR + BL/2; Q_ = tL + Yh
    find = lambda q, h: [i for i in range(16) if abs(Q_[i] - q) < .01 and abs(Yh[i] - h) < .01]
    fu, fd, fnu, fe, fuc, fdc = [find(*x) for x in ((2/3, 1/6), (-1/3, 1/6), (0, -.5), (-1, -.5), (-2/3, -2/3), (1/3, 1/3))]
    gens = np.array([T(i, j) for i in range(6) for j in range(6, 10)])
    def exchange(target):                                                   # sum over the 12 real bosons with |Y| = target
        ad = np.array([[np.trace(gj @ (np.diag(Yh) @ gi - gi @ np.diag(Yh)))/np.trace(gj @ gj) for gi in gens] for gj in gens])
        v, R = np.linalg.eigh(ad); R = R[:, abs(abs(v) - target) < 1e-6]
        return np.einsum('ab,aij,bkl->ijkl', (R @ R.conj().T).real, gens, gens), R.shape[1]
    (X, nx), (Xp, nxp) = exchange(5/6), exchange(1/6); mags, ratios = set(), set()
    for A, B in ((fu, fe), (fd, fnu)):                                      # (uc* q)(dc* l) via X, (uc* l)(dc* q) via X'
        for i in fuc:
            for k in fdc:
                for j in A:
                    for l in B:
                        x, xp = X[i, j, k, l] + X[k, l, i, j], Xp[i, l, k, j] + Xp[k, j, i, l]
                        if abs(x) + abs(xp) > 1e-9: mags.add(round(abs(x), 6)); ratios.add(np.round(xp/x, 6))
    print('bosons:', nx, nxp, '| vector-vector coefficient in units g^2/2M^2:', mags, '| X\' term / X term, all colours:', ratios)
    print('Fierz doubles it, so the two-spinor coefficient is g^2/M^2. Using g^2/M^2 before the Fierz step makes rates 4 times too big.')

def sec2():
    head('2. Exact zero of every two-body proton channel')
    rmax = 1/(R*abs(y)) - 1
    print('|<a,d2>| = |Vub|/sqrt(|Vus|^2+|Vub|^2) = %.5f (formula %.5f)' % (abs(y), abs(V[0, 2])/np.hypot(abs(V[0, 1]), abs(V[0, 2]))))
    relerr = np.hypot(errW['uds'], errW['usd'])
    print('w2/w1 = %.2f, relative error %.2f; r_max = %.1f, M_X\'/M_X <= %.2f +- %.2f' % (R, relerr, rmax, np.sqrt(rmax), .5*relerr*(rmax + 1)/np.sqrt(rmax)))
    Dc, Fc, mB = .80, .47, 1.15
    Rch = (1 + mp/(3*mB)*(Dc + 3*Fc))/(2*mp/(3*mB)*Dc); print('leading-order chiral perturbation theory instead: w2/w1 = %.2f, M_X\'/M_X <= %.2f' % (Rch, np.sqrt(1/(Rch*abs(y)) - 1)))
    for r in (.05, 1, 5, 20):
        M, z = hidden(r); o = amps(M, 1., 1/r)
        print('r=%-5g |<dc2,d1>|=%.4f  largest proton amplitude %.0e, n>nu K0 amplitude %.4f K1 GeV^2, unitarity error %.0e' % (
            r, abs(z), max(size(o[c]) for c in PROTON), size(o['n>nu K0']), max(abs(H(m, m) - np.eye(3)).max() for m in M)))
    M, z = hidden(1.); np.set_printoptions(precision=3, suppress=True)
    for n, m in (('|U_C^+ U|', H(M[0], U)), ('|U_C^+ D|', H(M[0], D)), ('|D_C^+ D|', H(M[1], D)), ('|E_C^+ U|', H(M[2], U)), ('|U_C^+ E|', H(M[0], M[5]))): print(n + '\n' + str(abs(m)))
    bad = 0
    for _ in range(200):                                                    # any hadronic inputs, complex ones too
        ww = dict(W); ww['usd'] = .04*np.exp(rng.normal()*.5 + 2j*np.pi*rng.random()); ww['uds'] = .11*np.exp(rng.normal()*.5 + 2j*np.pi*rng.random()); r = rng.uniform(.05, 3)
        if abs(ww['uds']/ww['usd'])*(1 + r)*abs(y) < 1: bad = max(bad, max(size(v) for c, v in amps(hidden(r, ww)[0], 1., 1/r, ww).items() if c[0] == 'p'))
    print('200 random complex values of w1, w2: largest proton amplitude left %.0e' % bad)
    eps = .10566/mp; print('muon mass: |W0|^2 - (m_mu/m_N)^2 |W1|^2 = %.4f (pion), %.4f (kaon) GeV^4, not zero' % tuple(W[k]**2 - eps**2*W1[k]**2 for k in ('pi', 'K0')))
    z2 = np.sqrt(1 - abs(V[0, 0])**2); print('Dirac neutrinos: the extra decays need |<dc2,d1>| = %.3f and also %.4f, so no exact zero' % (z2, abs(y)/R))
    def legs(r, Z):                                                         # the same zero after u -> Zu, d_i -> Zd_i, for any Z
        Uz, Dz = Z @ U, Z @ D; a = perp(Uz[:, 0], Dz[:, 0]); s_, f1 = np.vdot(a, Dz[:, 1]), Dz[:, 0]; n1 = size(f1)
        z = -W['uds']/W['usd']*(1 + r)*s_/n1
        if abs(z) > 1: return None
        dc2 = np.conj(z)*f1/n1 + np.sqrt(1 - abs(z)**2)*perp(a, f1)
        return complete(c0=a), complete(c0=a, c1=dc2), complete(c2=unit(Uz[:, 0])), Uz, Dz, complete(c2=a), rand_u()
    b3 = np.diag([0, 0, 1.])                                                # the direction the top loop picks out
    mv = [legs(1., I + e_*b3) for e_ in (-.3, -.03, .03, .3)]; rz = [legs(1., I + .3*(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))) for _ in range(200)]; rz = [m for m in rz if m]
    print('a correction Z on every quark-doublet leg moves the zero but keeps it: top-loop shape, largest proton amplitude %.0e; %d random Z inside the window, %.0e' % (
        max(max(size(amps(m, 1., 1.)[c]) for c in PROTON) for m in mv), len(rz), max(max(size(amps(m, 1., 1.)[c]) for c in PROTON) for m in rz)))

def sec3():
    head('3. The six channels, and what opens when one is dropped')
    twin = {'p>e+pi0': 'n>e+pi-', 'p>mu+pi0': 'n>mu+pi-'}
    def drop_charged(al, be, r):
        """a = dc1 = d3, dc2 = d2: only the channel with lepton al and down quark be survives. r=0 here means X alone."""
        k2 = 1/r if r else 0.; a = d3; bl = 1 - al; bq = 1 - be
        P = np.zeros((3, 3)); P[al, be] = P[bl, 2] = P[2, bq] = 1; EC = D @ P.T
        c = [np.vdot(a, u)*x.conj() + k2*np.vdot(x, u)*a.conj() for x in (d3, d2)]
        e_bl = perp(c[0].conj(), c[1].conj()); e_al = perp(c[bq].conj(), e_bl)
        E = complete(**{'c%d' % bl: e_bl, 'c%d' % al: e_al})
        return (complete(c0=a), complete(c0=d3, c1=d2), EC, U, D, E, rand_u())
    for r in (0, 1, 10):
        out = []
        for al, l in enumerate(('e+', 'mu+')):
            for be, q in enumerate(('pi0', 'K0')):
                ch = 'p>%s%s' % (l, q); out.append(others(drop_charged(al, be, r), r, (ch, twin.get(ch))))
        print('%-8s dropping any one charged channel leaves at most %.0e in all the rest' % ('X alone' if not r else 'r=%g' % r, max(out)))
    M = (complete(c0=a_hide), rand_u(), complete(c2=u), U, D, rand_u(), rand_u()); print('X alone, both nu K channels dropped: rest at most %.0e' % others(M, 0, ('p>nu K+', 'n>nu K0')))
    for r in (1, 20): print('r=%g, n>nu K0 dropped: %.0e; p>nu K+ dropped: %.0e' % (r, others(hidden(r)[0], r, ('n>nu K0',)), others(hidden(r, ch='n')[0], r, ('p>nu K+',))))
    print('window when p>nu K+ is the one dropped: r <= %.1f' % (W['dsu']/(W['uds']*abs(y)) - 1))

def best(r, starts=8):
    k2 = 1/r if r else 0.; x0 = flat(near(r if r else 1.)[0]); return min(np.sqrt(2*lsq(lambda x: fvec(famps(x, k2), CH), x0 + (0 if k == 0 else .3**(k % 3)*rng.normal(size=42)), 150).cost) for k in range(starts))
def sec4():
    head('4. How close to zero all channels can get')
    M, e_ = near(1.); o = amps(M, 1., 1.); print('analytic near-zero, r=1: |eps| = %.5f, surviving coefficient (1+r)|eps|^2 = %.2e K1 (actual %.2e); amplitudes p>nu K+ %.1e, n>nu K0 %.1e, rest %.0e' % (
        e_, 2*e_**2, size(o['p>nu K+'])/W['uds'], size(o['p>nu K+']), size(o['n>nu K0']), others(M, 1., ('p>nu K+', 'n>nu K0'))))
    A1, A0 = best(1.), best(0); gen = np.median([np.sqrt(np.sum(vec(amps(mats(rng.normal(size=77)), 1., 1.), CH)**2)) for _ in range(300)])
    print('smallest combined amplitude found (units K1 GeV^2): both bosons r=1 %.1e, X alone %.1e, median of random matrices at r=1 %.2f' % (A1, A0, gen))
    M = [rand_u() for _ in range(5)]; M = (M[0], M[1], M[2], U, D, M[3], M[4]); o, of = amps(M, 1., .3), famps(flat(M)[None], .3)
    print('the batch amplitudes used in the searches agree with those of section 2 to %.0e' % max(abs(size(o[c]) - size(of[c])) for c in LIM))
    def six():                                                          # the six channels of theorem 3 only, p>nu pi+ left out
        d_ = lambda *c: unit(D @ np.array(c, complex)); t = .002*(rng.normal(size=6) + 1j*rng.normal(size=6)); a, d1c = d_(t[0], t[1], 1), d_(1, t[2], t[3])
        dc2 = d_(t[4], t[5], 1); dc2 = unit(dc2 - d1c*np.vdot(d1c, dc2)); s_ = lsq(lambda x: fvec(famps(x, 1.), SIX), flat((complete(c0=a), complete(c0=d1c, c1=dc2), rand_u(), U, D, rand_u())), 150); return np.sqrt(2*s_.cost), s_.x
    v_, x_ = min((six() for _ in range(24)), key=lambda t: t[0]); o = famps(x_[None], 1.)
    print('the six channels alone, r=1: combined amplitude down to %.1e with p>nu pi+ at %.2f; mass reach there: six %.1e GeV, p>nu pi+ %.1e GeV' % (v_, size(o['p>nu pi+']), max(reach(c, size(o[c])) for c in SIX), reach('p>nu pi+', size(o['p>nu pi+']))))

def running(M, mz=91.19, mb=4.18):
    a3 = .118; ab = a3/(1 - a3*(23/3)/(2*np.pi)*np.log(mz/mb)); a2 = ab/(1 - ab*(25/3)/(2*np.pi)*np.log(mb/2)); L = np.log(M/mz)/(2*np.pi)
    f = lambda inv, b, p: ((inv - b*L)/inv)**p
    s_ = f(1/.118, -7, 2/7)*f(29.57, -19/6, 27/38); lo = (ab/a3)**(6/23)*(a2/ab)**(6/25)
    return lo*s_*f(59., 4.1, -11/82), lo*s_*f(59., 4.1, -23/82)
def sec5():
    head('5. Masses and lifetimes. alpha_G = 1/40, running factor %.1f. Masses scale as sqrt(alpha_G x factor).' % ARG)
    print('one-loop running factor, Standard Model fields only: ' + ', '.join('M=%.0e: %.2f/%.2f' % ((m,) + running(m)) for m in (5e13, 1e15, 1e16)))
    o = amps((U, D, D, U, D, D, I), 1., 1.)   # no mixing beyond CKM, leptons aligned with down quarks
    base = {c: reach(c, size(o[c])) for c in LIM}; bc = max(base, key=base.get); M0 = base[bc]
    print('no extra mixing, M_X\'=M_X: strongest limit %s gives M_X > %.1e GeV; tau(1e16 GeV) = %.1e yr' % (bc, M0, tau(bc, size(o[bc]), 1e16)))
    o = amps(hidden(1.)[0], 1., 1.); An = size(o['n>nu K0']); Mh = reach('n>nu K0', An)
    print('hidden point, r=1: amplitude %.2e K1 GeV^2, tau(n>nu K0) = %.1e yr x (M/1e16)^4, limit gives M_X > %.1e GeV, ratio to above %.0f; ten times the limit: %.1e' % (An, tau('n>nu K0', An, 1e16), Mh, M0/Mh, Mh*10**.25))
    print('   at M = 1e15 GeV: %.1e yr; at 5e15: %.1e yr' % (tau('n>nu K0', An, 1e15), tau('n>nu K0', An, 5e15)))

def floor(r, starts):
    """Minimise the largest (rate / limit) over all flavour matrices: weighted least squares, raising the weight of the worst channels."""
    k2 = 1/r if r else 0.; pre = {c: np.sqrt(rate(c, 1., 1e14)*LIM[c]*yr/hbar) for c in LIM}; b = (9e99,)
    for k in range(starts):
        x = flat(near(r if r else 1.)[0]) + (.1*(k % 3) + 1e-3)*rng.normal(size=42); wt = dict.fromkeys(LIM, 1.)
        if not r and k % 2: x[6:30] = rng.normal(size=24)
        for it in range(40):
            x = lsq(lambda q: fvec({c: v*pre[c]*wt[c] for c, v in famps(q, k2).items()}, LIM), x, 60 if it == 0 else 8, 1e-10).x
            o = famps(x[None], k2); t = np.array([(size(o[c])*pre[c])**2 for c in LIM]); b = min(b, (t.max(), t), key=lambda q: q[0])
            wt = {c: wt[c]*(size(o[c])*pre[c])**.5 for c in LIM}; nn = max(wt.values()); wt = {c: v/nn for c, v in wt.items()}
    return 1e14*b[0]**.25, {c: round(float(v/b[0]), 2) for c, v in zip(LIM, b[1])}
def sec5b(r, part):
    m, t = floor(r, 6); print('X alone' if not r else 'both, M_X\'=M_X', '- search %d, lowest M_X found that passes all ten limits: %.1e GeV; rate/limit' % (part, m), t)

def sec6():
    head('6. Symmetric Yukawas (10 + 126bar)')
    for r in (1., 1e9):
        o = amps((U, D, D, U, D, rand_u(), I), 1., 1/r); g = {c: rate(c, size(o[c]), 1e16) for c in ('p>nu pi+', 'p>nu K+', 'n>nu K0')}
        print('r=%.0e: |c(nu,d,dc)|^2 = %.3f K1^2 (formula %.3f), G(p>nuK+)/G(p>nupi+) = %.3f, G(n>nuK0)/G(p>nupi+) = %.3f' % (r, (size(o['p>nu pi+'])/W['pi'])**2, abs(V[0, 0])**2*(1 + 2/r) + 1/r**2, g['p>nu K+']/g['p>nu pi+'], g['n>nu K0']/g['p>nu pi+']))
    o = amps((U, D, D, U, D, D, I), 1., 1.); print('largest M reach from p>nu pi+ alone, r=1: %.1e GeV' % reach('p>nu pi+', size(o['p>nu pi+'])))

def sec7():
    head('7. One tuned fit with 10 + 126bar + 120, M_X\' = M_X (GUT-scale masses are round numbers)')
    q = np.array([0.4059494996083161, 0.3283669962671413, 0.0020256833198377005, 0.1545179197428255, 0.3448078210076054, 0.06085238099951591, -0.11248464176438187,
        0.002027295080682621, 0.010672284594981771, -0.05015740583336176, 0.1362303520680296, -0.0076176189379478466, 0.002286628932274422, 0.004049473512163439,
        0.0022088509428798047, 0.2246150253557767, -0.4126591186172198, -0.0009361441608306285, -0.004090066469794525, 0.006219761940124112, -0.002091906775806551,
        -0.4413642216661708, -1.5605945678925330, -0.1730480340811016, 0.2221947236667277, 0.5406712383829275, -0.3703431515675509, -0.3931102043471472,
        -1.5124840588695934, -0.10429901824910348, 1.9449728680669467, 32.305461180815385, 17.387220152612866])
    def yukawas(x):
        c = lambda i: x[i] + 1j*x[i + 1]; h = np.diag(x[:3]); f = np.array([[c(3), c(5), c(7)], [c(5), c(9), c(11)], [c(7), c(11), c(13)]]); g = np.array([[0, c(15), c(17)], [-c(15), 0, c(19)], [-c(17), -c(19), 0]])
        r_, s_, tu, tl, tD, k = 74*c(21), c(23), c(25), c(27), c(29), c(31); MD = r_*(h - 3*s_*f + tD*g)/74
        return r_*(h + s_*f + tu*g), h + f + g, h - 3*f + tl*g, -MD.T @ np.linalg.solve(f, MD) + k*f
    def diag(M): L, s_, Rh = np.linalg.svd(M); return L.conj()[:, ::-1], s_[::-1], Rh.conj().T[:, ::-1]
    def observables(x):
        (UC, mu, Uu), (DC, md, Dd), (EC, me, Ee), (_, mnu, Nn) = [diag(m) for m in yukawas(x)]; K = H(Uu, Dd); P = abs(H(Ee, Nn))**2
        J = (K[0, 1]*K[1, 2]*K[0, 2].conj()*K[1, 1].conj()).imag
        return np.r_[mu, md, me, abs(K[0, 1]), abs(K[1, 2]), abs(K[0, 2]), J, P[0, 2], P[0, 1]/(1 - P[0, 2]), P[1, 2]/(1 - P[0, 2]), (mnu[1]**2 - mnu[0]**2)/(mnu[2]**2 - mnu[0]**2)], (UC, DC, EC, Uu, Dd, Ee, Nn)
    target = np.array([.48e-3, .235, 74, 1.14e-3, .022, 1., .469e-3, .099, 1.684, .225, .0418, .00373, 3.1e-5, .0222, .307, .5, .0297]); sig = np.array([.1]*6 + [.03]*3 + [.01, .03, .05, .1, .05, .06, .12, .06])
    ob, M = observables(q); o = amps(M, 1., 1.); hi = amps((U, D, D, U, D, D, I), 1., 1.)
    tot = lambda o: sum(rate(c, size(o[c]), 1e16) for c in PROTON)
    print('largest miss %.1f per cent, chi^2 = %.4f for 17 numbers; |<a,u>| = %.4f, |<dc1,a>| = %.4f' % (100*abs(ob/target - 1).max(), (((ob/target - 1)/sig)**2).sum(), abs(H(M[0], M[3])[0, 0]), abs(np.vdot(M[1][:, 0], M[0][:, 0]))))
    print('proton two-body rate / rate with no extra mixing = %.1e; n>nu K0 amplitude %.3f K1 GeV^2' % (tot(o)/tot(hi), size(o['n>nu K0'])))
    mm = {c: reach(c, size(o[c])) for c in LIM}; print('mass reach at this point:', {c: '%.1e' % v for c, v in sorted(mm.items(), key=lambda t: -t[1])[:3]})
    sens = max(abs(np.log(observables(np.r_[q[:i], q[i]*(1 + 1e-6), q[i + 1:]])[0][:9]/ob[:9])).max()/1e-6 for i in range(33)); print('tuning: largest d ln(mass)/d ln(parameter) = %.0f' % sens)
    oo = [tot(amps(observables(q*(1 + .01*rng.normal(size=33)))[1], 1., 1.))/tot(hi) for _ in range(200)]; print('1 per cent random changes to the parameters: median rate ratio becomes %.1e' % np.median(oo))

def sec8():
    head('8. What survives, and how rigid the zero is')
    M, z = hidden(1.); Nu = coeffs(*M, 1., 1.)[2]; 
    print('surviving coefficients (K1 units): c(nu,d,sc) %.4f, c(nu,s,dc) %.4f; share of nu_tau %.6f' % (size(Nu(0, 1)), size(Nu(1, 0)), abs(H(M[5], M[6] @ unit(Nu(1, 0).conj())))[2]**2))
    def I3(m, m1, m2):                                                      # contact estimate, amplitude W/f_pi with f_pi = 0.130 GeV
        lam = lambda s_: (s_ - (m1 + m2)**2)*(s_ - (m1 - m2)**2)
        return quad(lambda s_: (1 - s_/m**2)/(8*np.pi)*np.sqrt(lam(s_))/s_/(8*np.pi)*(m*m - s_)/2/(2*np.pi), (m1 + m2)**2, m**2)[0]/(2*m)/.130**2
    print('crude contact estimate G(nu K pi)/G(nu K) at equal amplitude, NOT used in the paper: %.3f' % (I3(mp, mK0, mpi)/(mp/(32*np.pi)*ps(mp, mKp))))
    x0 = pack(M); f = lambda x: vec(amps(mats(x), 1., 1.), ['p>e+pi0', 'p>mu+pi0', 'p>e+K0', 'p>mu+K0', 'p>nu pi+', 'p>nu K+']); h = 1e-5
    J = np.array([(f(x0 + h*e1) - f(x0 - h*e1))/(2*h) for e1 in np.eye(77)]).T; sv = np.linalg.svd(J, compute_uv=False)
    print('real conditions %d, independent to first order at the hidden point %d (smallest kept %.1e, largest dropped %.1e)' % (J.shape[0], (sv > 1e-7).sum(), sv[sv > 1e-7].min(), sv[sv <= 1e-7].max() if (sv <= 1e-7).any() else 0))
    print('rough size of a top-loop correction, (y_t^2/16 pi^2) ln(M/M_Z) |V_td| with y_t=0.5, M=1e15: %.0e' % (.25/(16*np.pi**2)*np.log(1e15/91)*abs(V[2, 0])))
    print('two-body phase space nu K*(892) / nu K: %.3f' % (ps(mp, mKst)/ps(mp, mKp)))

# ---------------------------------------------------------------- total proton rate, two- and three-body
# Widths of arXiv:2605.17525: two-body (D.2, D.4), three-body without (B.1, B.2) and with (C.9, C.10) vector mesons, in units
# (0.1 GeV)^5 |C|^2. Their C_dsu = -N12 and C_sud = N21, checked on both two-body kaon channels. 'LR' = first column of their operators.
def forms(had, vec=True, f3=1.):
    """Hermitian forms: per lepton on (c(e,dc), c(ec,d)) for d and for s, a number for N11, and a 2x2 form on (N12, N21)."""
    pi2, xpi, K2_, xK = np.array([19.7, 19.4]), np.array([-.0013, -.26]), np.array([6.7, 6.5]), np.array([.0078, 1.56]); n2 = 39.24
    eta, xeta = np.array([.095, .12]), np.array([.00048, .097]); q2 = np.array([[.73, 2.88], [2.88, 11.3]], complex)
    if had == 'lattice':                                                    # lattice two-body strengths, their pattern in the lepton mass
        g = lambda w_, m: mp/(32*np.pi)*ps(mp, m)*w_**2*1e5; k1, k2 = g(W['pi']/2**.5, mpi0)/19.7, g(W['K0'], mK0)/6.7
        pi2, xpi, K2_, xK, n2 = pi2*k1, xpi*k1, K2_*k2, xK*k2, g(W['pi'], mpi); q2 = g(1, mKp)*np.outer([W['usd'], W['uds']], [W['usd'], W['uds']]) + 0j
    if vec: p3, x3, k3, y3, n3, a, b, c, ci = [3.34 + .42 + .0043, 2.96 + .39 + .0027], [.0026 + .00013, .46 + .024], [.11 + .053, .052 + .01], [.00071, .020], 5.153 + .008, .136 + .02, .277 + .152, .23 - .061, .026 - .013
    else: p3, x3, k3, y3, n3, a, b, c, ci = [2.52 + .42 + .0043, 2.24 + .39 + .0027], [.0021, .318 + .024], [.049 + .0083, .033 + .0074], [.00009, .0086], 3.495 + .008, .137 + .019, .135 + .075, .2 - .037, 0.
    q3 = np.array([[a, -c/2 - .5j*ci], [-c/2 + .5j*ci, b]]); sq = lambda d_, x_: np.array([[d_, x_], [x_, d_]])
    return ([sq(pi2[i] + eta[i] + f3*p3[i], xpi[i] + xeta[i] + f3*x3[i]) for i in (0, 1)], [sq(K2_[i] + f3*k3[i], xK[i] + f3*y3[i]) for i in (0, 1)], n2 + f3*n3, q2 + f3*q3, f3*q3)
def dfp_forms():
    """The two-body widths of hep-ph/0410198 with its own chiral inputs, common factor left out."""
    D_, F_, b_ = .81, .44, mp/1.15; kp, kk = ps(mp, mpi)*(1 + D_ + F_)**2, ps(mp, mK0)*(1 + b_*(D_ - F_))**2; g_ = np.array([2*b_*D_/3, 1 + b_*(D_ + 3*F_)/3])
    return [np.eye(2)*kp/2]*2, [np.eye(2)*kk]*2, kp, ps(mp, mKp)*np.outer(g_, g_) + 1e-12*np.eye(2), 0
def strategy_A(F, k2, starts, up=ub, point=False):
    """Least squares over all the flavour vectors (42 real numbers) from random starts."""
    ch = lambda q: np.linalg.cholesky(q).conj().T; P, K, Q, s_ = [ch(m) for m in F[0]], [ch(m) for m in F[1]], ch(F[3]), np.sqrt(F[2])
    def g(x):
        C1, C2, n11, n12, n21 = fast(x, k2, up); v = []
        for l in (0, 1):
            for b, m in ((0, P[l]), (1, K[l])): v += [m[0, 0]*C1[l][b] + m[0, 1]*C2[l][b], m[1, 1]*C2[l][b]]
        v = np.concatenate([np.array(v).T, s_*n11, Q[0, 0]*n12 + Q[0, 1]*n21, Q[1, 1]*n21], 1); return np.concatenate([v.real, v.imag], 1)
    s_ = min((lsq(g, rng.normal(size=42), 150) for _ in range(starts)), key=lambda s: s.cost); return (2*s_.cost, s_.x) if point else 2*s_.cost
def strategy_B(F, k2, starts):
    """The leptons are minimised exactly by singular values; the other three vectors by a quasi-Newton search on the logarithm.
    The smallest eigenvalue of each lepton form is used, so for the same quark vectors this can't exceed the true rate."""
    wp, wK = [np.sqrt(min(np.linalg.eigvalsh(m)[0] for m in f)) for f in F[:2]]; h = np.r_[np.zeros((1, 18)), 1e-7*np.eye(18), -1e-7*np.eye(18)]
    def f(x):
        x = x + h; a, dc = one(x[:, :6]), two(x[:, 6:]); t = dot(a, ub)[:, None]; n11, n12, n21 = nus(a, dc, k2); v = np.stack([n12, n21], 1)
        g = F[2]*np.sum(abs(n11)**2, 1) + np.einsum('mil,ij,mjl->m', v.conj(), F[3], v).real
        for p, q in ([t*EYE[b] + a[:, b, None].conj()*ub for b in (0, 1)], [t.conj()*dc[b] + k2*dot(dc[b], ub)[:, None].conj()*a for b in (0, 1)]): g += np.linalg.svd(np.stack([wp*p, wK*q], 1), compute_uv=False)[:, 1]**2
        g = np.log(g + 1e-15); return g[0], (g[1:19] - g[19:])/2e-7
    return np.exp(min(minimize(f, rng.normal(size=18), jac=True, method='BFGS', options=dict(maxiter=400, gtol=1e-5)).fun for _ in range(starts)))
life = lambda G: hbar/(G*1e-5*(4*np.pi*alphaG*ARG/1e32)**2)/yr
def exact3(F, had, r):                                                      # nu K pi rate at the exact zero; the cancellation uses this set's own w2/w1
    Rr = R if had == 'lattice' else 2.88/.73
    if Rr*(1 + r)*abs(y) > 1: return None
    v = (1 + 1/r)*abs(y)*np.array([-Rr, 1]); return (v @ F[4] @ v).real
def sec9a(had, vec, r):
    F = forms(had, vec); k2 = 1/r if r else 0.; A = strategy_A(F, k2, 30); B = strategy_B(F, k2, 20) if vec else None; ex = exact3(F, had, r) if r else None
    print('%-8s %-10s %-12s least rate A %.3e%s -> longest total lifetime %.1e yr (%.1e in the 1/alpha^2 form)%s' % (had, 'vectors' if vec else 'no vectors', 'M\'/M=%.2f' % r**.5 if r else 'X alone', A, ' B %.3e' % B if B else '', life(A), life(A)*alphaG**2, '; at the exact two-body zero %.1e yr' % life(ex) if ex else ''))
def sec9b():
    F = dfp_forms(); m = strategy_A(F, 0., 30); case = 2*F[1][0][0, 0]*abs(V[0, 2])**2
    print('X alone with the 2005 paper\'s own hadronic inputs: least two-body rate is %.2f times below its case (c)' % (case/m))
    print('updating its alpha = 0.003 GeV^3 and factor 1.43 to 0.01257 and %.1f multiplies rates by %.0f, so 6.0e39 becomes %.1e' % (ARG, (.01257/.003*ARG/1.43)**2, 6e39/(.01257/.003*ARG/1.43)**2))
    for had, qn in (('chiral', [[3.03, -5.835], [-5.835, 11.24]]), ('lattice', None)):  # what survives at the best point, r=1
        F = forms(had); m, x = strategy_A(F, 1., 30, point=True); v = np.concatenate(fast(x[None], 1.)[3:]); o = famps(x[None], 1.); q = lambda M_: np.einsum('il,ij,jl', v.conj(), np.array(M_), v).real
        kn = q(qn) if qn else rate('n>nu K0', size(o['n>nu K0']), 1e16)/(1e-5*(4*np.pi*alphaG*ARG/1e32)**2)
        print('best point, %s, r=1: share of nu K pi %.2f; n>nu K0 rate / total proton rate %.0f; |N12| %.1e, |N21| %.1e K1' % (had, q(F[4])/m, kn/m, size(v[0]), size(v[1])))
    for f3 in (.3, 3.): print('three-body widths times %.1f, r=1: longest total lifetime %.1e yr' % (f3, life(strategy_A(forms('chiral', True, f3), 1., 30))))
    v2 = V[0].copy(); v2[2] /= 2; v2 = v2/np.linalg.norm(v2); F = forms('chiral')
    print('halving V_ub divides the least rate by %.1f (X alone) and %.1f (r=1); |V_ub|^2 and |V_ub/V_us|^4 would give 4 and 16' % tuple(strategy_A(F, k, 30)/strategy_A(F, k, 30, v2.conj()) for k in (0., 1.)))

JOBS = [(sec1,), (sec2,), (sec3,), (sec4,), (sec5,), (sec5b, 0, 1), (sec5b, 0, 2), (sec5b, 1., 1), (sec5b, 1., 2), (sec6,), (sec7,), (sec8,)]
RS = (0, 1, 4, 9, 16); JOBS += [(sec9a, h, True, r) for h in ('chiral', 'lattice') for r in RS] + [(sec9a, 'chiral', False, r) for r in (0, 1)] + [(sec9b,)] + [(sec9a, h, True, r) for h in ('chiral', 'lattice') for r in (.25, .01)]
def run(i):
    global rng
    rng = np.random.default_rng(47 + i); buf = io.StringIO(); np.set_printoptions(precision=3, suppress=True)
    with contextlib.redirect_stdout(buf): JOBS[i][0](*JOBS[i][1:])
    return i, buf.getvalue()
if __name__ == '__main__':
    out = {}
    with mp_.Pool() as pool:
        for i, s_ in pool.imap_unordered(run, sorted(range(len(JOBS)), key=lambda i: JOBS[i][0].__name__ not in ('sec5b', 'sec7', 'sec4'))): out[i] = s_
    for i in range(len(JOBS)):
        if JOBS[i][0].__name__ not in ('sec5b', 'sec9b') and not (JOBS[i][0] is sec9a and JOBS[i][1:] != ('chiral', True, 0)): print()
        if JOBS[i][1:] == ('chiral', True, 0): head('9. Least total proton rate over all flavour matrices, units K1^2 (0.1 GeV)^5; lifetimes at M_X = 1e16 GeV scale as M_X^4')
        print(out[i], end='')
