"""Explicit local media with H>0 for each k: exact numerical response vs the closed forms in S-BLIND.md.
Fields: N_i (constraint), gauge tensor h_ij with momentum pi_ij, spin-0 q_a (some may sit in an ungauged
tensor s_ij), optional vector w_i coupled to P_i.  L = pi.hdot + ... - H + N_i(P_i + 2 d_j pi_ij) + T_ij D_ij/2 + rho g.q"""
import numpy as np
from scipy.optimize import brentq
from s_blind_core import ppn, SYM, ALL9
B = np.array(SYM); I3 = np.eye(3); tB = np.einsum('aii->a', B)
WMAG = []


def medium(g, K, Nk, d, lam=-1e7, c=None, tens=None, vec=None, ratio=None, A=None, stiff=1e5, curl=1e4):
    """g,K,Nk,d: scalars (rho coupling, stiffness, inverse mass, D_ij = delta_ij d.q).  c: pi_ii (c.p) in H.
    tens=(gs,ds,es,Ns,(a0,a1,a2,a3)): ungauged s_ij, rho gs s_ii, D_ij += ds delta s_ii + es s_ij.
    vec=(gw,cT2,cL2): w.P coupling.  ratio=A/B antisymmetric modulus: non-symmetric pi_ij."""
    n = len(g); c = np.zeros(n) if c is None else np.asarray(c, float)
    E = np.array(ALL9) if ratio is not None else B; m = len(E); tE = np.einsum('aii->a', E)
    ns = 6 if tens else 0; nv = 3 if vec else 0
    ix = {}; o = 0
    for nm, sz in (('N', 3), ('h', m), ('pi', m), ('q', n), ('p', n), ('s', ns), ('ps', ns), ('w', nv), ('pw', nv)):
        ix[nm] = slice(o, o+sz); o += sz

    def Hblocks(k):
        k2 = k@k; kh = k/np.sqrt(k2); H = np.zeros((o, o))
        Pp = I3-np.outer(kh, kh)
        sy = .5*(E+E.transpose(0, 2, 1)); an = E-sy
        # pi energy, symmetric case A(pi^2-lam tr^2); non-symmetric Pi=2pi: A/4 sym + (A/ratio)/4 antisym
        f = 1. if ratio is None else .25
        H[ix['pi'], ix['pi']] = 2*A*f*(np.einsum('aij,bij->ab', sy, sy)-lam*np.outer(tE, tE)
                                       + (0 if ratio is None else 1/ratio)*np.einsum('aij,bij->ab', an, an))
        cc = np.outer(tE, c)*(1. if ratio is None else .5)
        H[ix['pi'], ix['p']] = cc; H[ix['p'], ix['pi']] = cc.T
        H[ix['p'], ix['p']] = Nk; H[ix['q'], ix['q']] = k2*K
        hT = np.einsum('ij,ajl,lm->aim', Pp, sy, Pp)          # gauge-invariant k^4 (curvature^2) stiffness
        H[ix['h'], ix['h']] = stiff*k2**2*np.einsum('aij,bij->ab', hT, hT)
        if ratio is not None and curl:                       # |d_l e_im - d_m e_il|^2: local, k^2, gauge invariant
            eT = np.einsum('aij,jl->ail', E, Pp); H[ix['h'], ix['h']] = curl*k2*np.einsum('aij,bij->ab', eT, eT)
        if tens:
            a0, a1, a2, a3 = tens[4]; sk = np.einsum('aij,j->ai', B, kh); kk = sk@kh
            H[ix['s'], ix['s']] = k2*(a0*np.eye(6)+a1*sk@sk.T+a2*np.outer(tB, tB)+a3*(np.outer(kk, tB)+np.outer(tB, kk)))
            H[ix['ps'], ix['ps']] = tens[3]*np.eye(6)
        if vec:
            H[ix['w'], ix['w']] = k2*(vec[1]*Pp+vec[2]*np.outer(kh, kh)); H[ix['pw'], ix['pw']] = np.eye(3)
        return H

    def build(k, w):
        H = Hblocks(k); W = -H.astype(complex)
        for a, b in (('h', 'pi'), ('q', 'p'), ('s', 'ps'), ('w', 'pw')):
            z = -1j*w*np.eye(ix[a].stop-ix[a].start); W[ix[b], ix[a]] += z; W[ix[a], ix[b]] += z.conj().T
        dv = 1j*np.einsum('aij,j->ia', E, k)*(2 if ratio is None else 1)
        W[ix['N'], ix['pi']] = dv; W[ix['pi'], ix['N']] = dv.conj().T
        def src(rho, P, T):
            J = np.zeros(o, complex); J[ix['N']] = P
            J[ix['h']] = np.einsum('aij,ij->a', E, T)*(.5 if ratio is None else 1.)
            J[ix['q']] = rho*np.asarray(g)+.5*np.trace(T)*np.asarray(d)
            if tens: J[ix['s']] = rho*tens[0]*tB+.5*(tens[1]*np.trace(T)*tB+tens[2]*np.einsum('aij,ij->a', B, T))
            if vec: J[ix['w']] = vec[0]*P
            return J
        return W, src
    build.H = Hblocks; build.Nslice = ix['N']
    return build


def minH(b, seed=0):
    r = np.random.default_rng(seed); out = []
    for _ in range(20):
        H = b.H(r.normal(size=3)*10**r.uniform(-1, 1)); H = H[3:, 3:]; D = np.sqrt(np.diag(H)); D[D < 1e-9*D.max()] = 1; D = np.where(D == 0, 1, D)
        out.append(np.linalg.eigvalsh(H/np.outer(D, D)).min())
    return min(out)


def spd(r, n): m = r.normal(size=(n, n)); return m@m.T+.3*np.eye(n)


def scal(r, n):
    g = r.normal(size=n); K = spd(r, n); N = spd(r, n)*r.uniform(1, 20); x = np.linalg.solve(K, g); S = g@x
    d = r.normal(size=n); d += g*(2*S-d@x)/S                # gamma = 1
    u2 = x@np.linalg.solve(N, x)/S                          # <1/u^2>, force-weighted
    L = np.linalg.cholesky(K); ev, V = np.linalg.eigh(L.T@N@L); wt = (V.T@np.linalg.solve(L, g))**2/S
    assert abs((wt/ev).sum()-u2) < 1e-9
    return g, K, N, d, x, S, u2


def row(tag, b, pred, extra=''):
    S, gm, a1, a2, e = ppn(b, s=3e-4)
    print('%-34s gamma=%.5f a1=%9.1e a2=%9.5f pred=%9.5f fit=%.0e minH=%.1e %s' % (tag, gm, a1, a2, pred, e, minH(b), extra)); return a2


if __name__ == '__main__':
    r = np.random.default_rng(1)
    print('(a) trace-only stress; pi_ii and p mixed by c; bound a2 >= <1/u^2>')
    worst = 9
    for t in range(8):
        n = r.integers(1, 4); g, K, N, d, x, S, u2 = scal(r, n); A = 4*S
        lam = r.uniform(-1, .3) if t else -1e7
        Ni = np.linalg.inv(N); c = r.normal(size=n) if t % 2 else np.zeros(n)
        if t == 7:  # tune c so the excess vanishes at finite lam
            c = -x*(A/2)/(x@Ni@x)
        room = 2*A*(1/3-lam)                                 # need c N^-1 c < 2A(1/3-lam)
        if c@Ni@c > .9*room:
            if t == 7: lam = 1/3-(c@Ni@c)/.9/2/A
            else: c = c*np.sqrt(.5*room/(c@Ni@c))
        ex = (2/S)*(c@Ni@x+A/2)**2/(4*(A*(.5-lam)-.5*c@Ni@c))
        a2 = row('  n=%d lam=%.3g' % (n, lam), medium(g, K, N, d, lam=lam, c=c, A=A), u2+ex, '<1/u2>=%.5f' % u2); worst = min(worst, a2-u2)
    print('  smallest a2-<1/u2> = %.1e' % worst)
    # random search of the closed form
    m = 9e9
    for _ in range(200000):
        S = 1.; A = 4.; i2 = 10**r.uniform(-4, 1); lam = 1/3-10**r.uniform(-3, 2); y = r.normal(); z2 = abs(r.normal()); room = 2*A*(1/3-lam)
        n2 = y*y/i2+z2                                       # c N^-1 c >= (c N^-1 x)^2/(x N^-1 x)
        if n2 < room: m = min(m, 2*(y+A/2)**2/(4*(A*(.5-lam)-.5*n2)))
    print('  200000 random positive media: smallest excess %.1e (never negative)' % m)

    print('(b) ungauged tensor s_ij, longitudinal stress; a3 tuned to a2=0')
    g, K, N, d, x, S1, u2 = scal(r, 2)
    def tens(a3, full=False):
        gs, ds, es, Ns, a0, a1, a2 = .5, .1, .8, 6., 1., .3, .2
        M = np.array([[a0*2+4*a2, 2*a2+2*a3], [2*a2+2*a3, a0+a1+a2+2*a3]])  # basis: (delta-kk), kk
        y = np.linalg.solve(M, gs*np.array([2., 1.]))        # s0 = y0(delta-kk)+y1 kk
        tr = 2*y[0]+y[1]; S = S1+gs*tr
        b0 = es*(y[1]-y[0])/(2*S)                            # D_ij = 2S(gamma delta + b kk)
        dd = d+g*(2*S-ds*tr-es*y[0]-d@x)/S1                  # gamma = 1
        iu = (x@np.linalg.solve(N, x)+(2*y[0]**2+y[1]**2)/Ns)/S
        p = 2*b0+iu
        return (medium(g, K, N, dd, A=4*S, tens=(gs, ds, es, Ns, (a0, a1, a2, a3))), p, b0, iu, np.linalg.eigvalsh(M).min())
    for a3 in (-.5, 0., .5, ):
        b, p, b0, iu, me = tens(a3); row('  a3=%.2f' % a3, b, p, 'b=%.4f <1/u2>=%.4f' % (b0, iu))
    a3s = np.linspace(-.6, 1.2, 400); f = [tens(a)[1] for a in a3s]; ok = [i for i in range(399) if f[i]*f[i+1] < 0 and tens(a3s[i])[4] > 0]
    for i in ok[:2]:
        a3 = brentq(lambda a: tens(a)[1], a3s[i], a3s[i+1]); b, p, b0, iu, me = tens(a3); row('  a3=%.6f TUNED' % a3, b, p, 'b=%.4f <1/u2>=%.4f' % (b0, iu))

    print('(c) non-symmetric pi_ij, antisymmetric modulus B; a2 = <1/u2> - 3A/B')
    for t in (.01, .3, None, 1.):
        g, K, N, d, x, S, u2 = scal(np.random.default_rng(5), 2)
        q = u2/3 if t is None else t; A = 4*S*(1+q)
        row('  A/B=%.4f%s' % (q, ' TUNED' if t is None else ''), medium(g, K, N, d, A=A, ratio=q), u2-3*q, '<1/u2>=%.4f' % u2)

    row('  A/B=0.3, no curl stiffness', medium(g, K, N, d, A=4*S*1.3, ratio=.3, curl=0), u2-.9, '(e_[ij] has zero wave speed: 1PN form fails)')
    print('(d) vector w_i coupled to P_i; a2 = <1/u2> + gL - (3/4) gT')
    for t in ((1., 1.), (.3, 3.), None):
        g, K, N, d, x, S, u2 = scal(np.random.default_rng(5), 2)
        gT, gL = (4*u2/3+.4, .3) if t is None else (t[0], t[0]/t[1])
        A = S*(4+gT); row('  gT=%.3f gL=%.3f%s' % (gT, gL, ' TUNED' if t is None else ''), medium(g, K, N, d, A=A, vec=(1., 1/(gT*S), 1/(gL*S))), u2+gL-.75*gT, '<1/u2>=%.4f' % u2)
    print('bounds: a2>=c^2/u^2:', ['%.1e -> u > %.0f c' % (a, a**-.5) for a in (1.6e-9, 2.4e-7)])
    print('caveat: symmetric h_ij has only k^4 stiffness (k^2 one is a k^2(|h_TT|^2-2 zeta^2), indefinite)')
    g, K, N, d, x, S, u2 = scal(np.random.default_rng(5), 2)
    for st in (1e5, 1e-3, 1e-8):
        row('  k^4 stiffness %.0e' % st, medium(g, K, N, d, A=4*S, stiff=st), u2, '(large fit = 1PN form fails)')
    kh = np.array([.48, .6, .64]); P = I3-np.outer(kh, kh); r = np.random.default_rng(2)
    for _ in range(2):                                       # polynomial form of k^2 stiffness: check identity
        h = np.einsum('a,aij', r.normal(size=6), B); z = np.sum(P*h)/2; hT = P@h@P-z*P
        poly = np.sum(h*h)-2*(h@kh)@(h@kh)+2*np.trace(h)*(kh@h@kh)-np.trace(h)**2
        print('  |h_TT|^2-2zeta^2 = %.10f, local polynomial form = %.10f' % (np.sum(hT*hT)-2*z*z, poly))
