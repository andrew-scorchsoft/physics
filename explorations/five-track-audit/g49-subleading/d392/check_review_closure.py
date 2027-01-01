"""Checks for REVIEW-CLOSURE.md: an attempt to break 'S = 15 pi' (Agmon thesis, chapter 2, as corrected in d391).

Independent of the d391 scripts: nothing is imported from them. About 10 s.
A = delta-tau disc one-point amplitude, A2 = disc two-point, S = bracket of thesis (2.34)/(2.66), L = lambda-tilde.
'Thesis units' means A = -2/pi, which goes with the printed annulus entry -pi + 2L.
"""
import itertools
import numpy as np, sympy as sp, mpmath as mp
pi = sp.pi


# ---------------------------------------------------------------- 1. the requirement, from the exact coefficient
def requirement():
    # exact charge-one mode of f^(0,0): sqrt(y) K_1(2 pi y) e^{2 pi i tau_1}; D_w = i y d_tau + w/2
    mp.mp.dps = 40
    def raise_(f, w):
        return lambda y: y/2*mp.diff(f, y) - mp.pi*y*f(y) + mp.mpf(w)/2*f(y)
    f = lambda y: mp.sqrt(y)*mp.besselk(1, 2*mp.pi*y)*mp.exp(2*mp.pi*y)
    # work with g = f e^{2 pi y}: y/2 d_y f -> y/2 g' - pi y g
    def raise_g(g, w): return lambda y: y/2*mp.diff(g, y) - 2*mp.pi*y*g(y) + mp.mpf(w)/2*g(y)
    def c(g, n):       # coefficient of 1/y relative to y^n, Richardson on large y
        h = lambda y: g(y)/mp.mpf(y)**n
        a = [h(mp.mpf(10)**3*2**j) for j in range(5)]
        lead = a[:]
        for m in range(1, 5): lead = [(2**m*lead[j+1]-lead[j])/(2**m-1) for j in range(len(lead)-1)]
        L0 = lead[0]
        b = [(a[j]/L0-1)*mp.mpf(10)**3*2**j for j in range(5)]
        for m in range(1, 4): b = [(2**m*b[j+1]-b[j])/(2**m-1) for j in range(len(b)-1)]
        return b[0]
    g, cs = f, []
    for w in range(4):                          # N = w + 4
        cs.append(c(g, w)); g = raise_g(g, w)
    assert abs(cs[0]-3/(16*mp.pi)) < 1e-7
    for w in range(3): assert abs(cs[w+1]-cs[w]+mp.mpf(w)/(2*mp.pi)) < 1e-6      # c_{N+1}-c_N = (4-N)/(2 pi)
    # thesis C_1 = (pi/16) c : 3/256 at N=4 and steps (4-N)/32, i.e. (1.10), (1.96)
    assert abs(mp.pi/16*cs[0]-mp.mpf(3)/256) < 1e-7
    # only the ratio a1/a0 = -4 is used:  (A^-2)[8 N(N-1)/2 - 2N] + N S/A   (the -2N is (2.39), momentum conservation)
    S, A = sp.symbols('S A')
    s = sp.solve(sp.Eq((-2+S*A)/8, -4), S)[0]
    assert sp.simplify(s+30/A) == 0 and s.subs(A, -2/pi) == 15*pi and s.subs(A, 2/pi) == -15*pi
    # absolute size: a0 itself fixes |A|. Relative weight of a pair = 8/(C_D A^2), C_D = 4 pi^3 tau_2 (1.48), A = 2i/pi
    assert sp.simplify(8/(4*pi**3*(2*sp.I/pi)**2)+1/(2*pi)) == 0                 # equals the exact N^2 slope
    assert sp.simplify(8/(4*pi**3*(2*sp.sqrt(2)*sp.I/pi)**2)+1/(4*pi)) == 0      # (1.47) as printed misses it by 2
    print('ok requirement: S*A = -30, so 15 pi for A=-2/pi')


# ---------------------------------------------------------------- 2. gamma matrices and the l_k question
def gam():
    s0, x, y, z = np.eye(2), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]).astype(complex)
    out = []
    for a in range(5):
        for s in (x, y):
            m = np.eye(1)
            for f in [z]*a+[s]+[s0]*(4-a): m = np.kron(m, f)
            out.append(m)
    return np.array(out)
Gm = gam(); I32 = np.eye(32)
sl = lambda v: np.einsum('m,mab->ab', v, Gm)
rng = np.random.default_rng(3)
def null():
    v = rng.normal(size=10)+1j*rng.normal(size=10); v[9] = np.sqrt(-np.sum(v[:9]**2)+0j); return v
def ell(p):
    q = null(); return q/(q@p)


def lk_term():
    p, k = null(), null()
    lk, lp = ell(k), ell(p)
    lam = sl(k)@(rng.normal(size=32)+1j*rng.normal(size=32))
    assert abs(sl(k)@lam).max() < 1e-10
    u = [Gm[m]@lam-k[m]*(sl(lk)@lam) for m in range(10)]
    # (a) broken-supersymmetry image of the dilatino polarisation = dilaton polarisation e0(k) + a pure diffeomorphism
    for m, n in itertools.product(range(10), repeat=2):
        lhs = .5*(Gm[n]@u[m]+Gm[m]@u[n])
        e0 = ((m == n)-k[m]*lk[n]-k[n]*lk[m])*lam
        diff = .5*(k[m]*sl(lk)@Gm[n]+k[n]*sl(lk)@Gm[m])@lam
        assert abs(lhs-e0-diff).max() < 1e-9
    # (b) so e = eta - (k zeta + zeta k), zeta_n = gamma_n lk-slash/2; (2.38) gives 2 zeta.p for each such vector
    pred = sl(p)@sl(lk)@lam
    blind = 2*(lk@p)*lam-sl(lk)@sl(p)@lam        # A2's own 2 l_k.p, plus -(2/pi)(pi/4+pi/4) lk-slash p-slash from BLIND-MAPS
    assert abs(pred-blind).max() < 1e-9*abs(pred).max()
    # (c) a shift l_k -> l_k + a (a.k=0) is pure gauge: parameter a-slash lam, allowed because k-slash a-slash lam = 0,
    #     and the leading coupling gamma.u = 8 lam does not see it. Only p-slash (a-slash lam) survives.
    a = null(); a = a-(a@k)*lk
    assert abs(sl(k)@sl(a)@lam).max() < 1e-9 and abs(sum(Gm[m]@u[m] for m in range(10))-8*lam).max() < 1e-9
    # (d) the phi shift left over, theta lk-slash gamma^m lam(x), is divergence-free
    assert abs(sl(lk)@sl(k)@lam).max() < 1e-9
    # (e) uniqueness: with l_p, l_k varied independently the structures are linearly independent on lam(k)
    rows = []
    for _ in range(40):
        lp, lk = ell(p), ell(k); w = I32
        rows.append(np.array([lam, sl(lp)@sl(p)@lam, sl(lk)@sl(p)@lam, (lp@k)*lam, (lk@p)*lam]))
    M = np.transpose(np.array(rows), (0, 2, 1)).reshape(-1, 5)
    sv = np.linalg.svd(M, compute_uv=False); assert sv[-1]/sv[0] > 1e-3
    # (f) cost of wrongly tracing it: tr(lk p)=16 lk.p, both halves pi/4, and sum_p lk.p = -lk.k = -1 over the other legs
    wrong = (pi/4+pi/4)*16*(-1)
    assert wrong == -8*pi
    print('ok l_k term: diffeomorphism, belongs to phi; wrongly traced it would give S = 7 pi')


def gauge_coefficients():
    """l_p -> l_p + a must act as a diffeomorphism xi: fixes the l_p parts of BOTH maps, with their normalisation."""
    p = null(); lp = ell(p); a = null(); a = a-(a@p)*lp
    A = 2/np.pi                                  # BLIND-MAPS signs
    # leading term A e^{ikx}: A * i k.xi = 2 a.k (from (2.38))  =>  xi = -i pi a
    xi = 2*a/(1j*A); assert np.allclose(xi, -1j*np.pi*a)
    # theta: frame rotation omega_{mn} = (d_n xi_m - d_m xi_n)/2 acts on lam as 1 - omega gamma gamma/4
    om = .5*1j*(np.outer(xi, p)-np.outer(p, xi))
    rot = -.25*np.einsum('mn,mab,nbc->ac', om, Gm, Gm)
    found = -(np.pi/4)*sl(a)@sl(p)               # from A3 - N A2 = -N A h, h containing (pi/4) lp-slash p-slash
    assert abs(rot-found).max() < 1e-9*abs(found).max()
    # phi, thesis units (A -> -A, xi = +i pi a): metric h = d xi + d xi^T = pi * sqrt8 e, and dx = (1 - h/2) phi
    h = 1j*(np.outer(p, 1j*np.pi*a)+np.outer(1j*np.pi*a, p)); de = -(np.outer(p, a)+np.outer(a, p))/np.sqrt(8)
    assert np.allclose(-h/2, -np.sqrt(2)*np.pi*de)  # the map x = phi(1 + 2L dtau - sqrt2 pi e)
    # the same h is the string metric exp(Phi/2): a dilaton phi = 2 pi dtau gives h = (phi/2)(eta - pl - lp), and
    # disc action 2 pi tau_2 * phi = C_D |A|/2 dtau (dilaton half)
    assert sp.simplify(2*pi*2*pi-4*pi**3*(2/pi)/2) == 0
    print('ok gauge covariance fixes pi/4 (theta) and sqrt2 pi (phi)')


# ---------------------------------------------------------------- 3. scaling prediction, row by row, no 15 pi used
def scaling():
    L = sp.symbols('L'); u = 2*pi                # dtau's dilaton half: Phi = 2 pi dtau
    q = sp.Rational
    # string frame Weyl factor exp(Phi/4) on lengths, exp(Phi/8) on theta; e0 has trace 8 not 10 in this gauge
    phi_row = u*(-10*q(1, 2)+8*q(1, 4))          # d phi = g_s^{-1/2} dx each, and the vielbein
    ghost = u*q(1, 2)                            # U(1) ghost, Sen 2104.11109 (4.50): total 7/2 = -5 + 8 + 1/2
    th_dil = u*(16*q(1, 2)-16*q(1, 8))           # d theta = g_s^{1/2} each, and dimension 1/2
    th_ax = u*16*q(1, 4)                         # theta has U(1) charge 1/4 of delta-tau's, D_w counts w/2
    found = dict(loop=-pi+2*L, seam=16*L-8*pi, Y=2*L, phi=4*pi-20*L, th_dil=12*pi, th_ax=8*pi)
    assert sp.expand(found['th_dil']-th_dil) == 0 and sp.expand(found['th_ax']-th_ax) == 0
    bos = sp.expand(found['loop']+found['seam']+found['Y']+found['phi'])
    assert bos == phi_row+ghost == -5*pi         # only this sum is scheme independent
    # seam alone, if the other three rows are granted
    assert sp.expand(phi_row+ghost-found['loop']-found['Y']-found['phi']-found['seam']) == 0
    assert sp.expand(sum(found.values())) == 15*pi
    print('ok scaling: bosonic+ghost+seam = -5 pi, theta = 12 pi + 8 pi')


# ---------------------------------------------------------------- 4. the curved wall, from (2.86) and (2.90)
def wall():
    lam, al = 300., 4000.
    for b in (.01, .3, 1., 2.7):
        for f in (0., .37):
            W1 = np.array([[1., b], [-(b+lam*f), 1-lam*f*b]]); W1[0] *= al*lam     # w1(z)
            W2 = np.array([[1., -b], [b+lam*f, 1-lam*f*b]]); W2[0] *= al*lam
            M = np.linalg.inv(W2)@np.array([[0, -1.], [1, 0]])@W1                   # w1 w2 = -1
            tr = np.trace(M)/np.sqrt(abs(np.linalg.det(M))); T = 2*np.arccosh(abs(tr)/2)   # translation length 2 pi t
            s = 2*b/(1+b*b)
            assert abs(T-np.log(al**2*lam**2*s**2)) < 1e-2, (b, f, T)
    # J = int cot^2 over 1/L<u<pi-1/L ; seam = 8J
    u, L = sp.symbols('u L', positive=True)
    J = 2*sp.cot(1/L)+2/L-pi
    assert sp.limit(J-2*L, L, sp.oo) == -pi
    print('ok wall height ln(a^2 L^2 sin^2 u), independent of f(beta)')


# ---------------------------------------------------------------- 5. how special is 15 pi among the alternatives?
def choices():
    """coefficients (constant/pi, L). Every alternative is a printed value, a slip reported in d391, or a plausible slip."""
    seam = {'none': (0, 0), 'flat wall': (0, 0), 'curved': (-8, 16)}
    Y = {'printed 2pi': (2, 2), 'from (2.155)': (1, 2), 'zero': (0, 2)}
    sym = {'factor 2': 1, 'no factor': 2}
    dU = {'pi (2.55)': 1, 'pi/2 (2.172)': sp.Rational(1, 2), '0': 0}
    tr = {'4pi': 4, '2pi': 2}
    th = {'20pi': 20, 'printed 16pi': 16, 'axion term lost': 12, 'no l_p trace': 24, 'kappa sign': 28, 'l_k traced': 12, 'sign (2.31)': -20}
    tab = []
    for c in itertools.product(seam.items(), Y.items(), sym.items(), dU.items(), tr.items(), th.items()):
        (ns, s), (ny, y), (nm, m), (nd, d), (nt, t), (nh, h) = c
        cst = -1+s[0]+y[0]-10*m*d+t+h; lam = 2+s[1]+y[1]-10*m
        tab.append((cst, lam, (ns, ny, nm, nd, nt, nh)))
    free = [r for r in tab if r[1] == 0]; hit = [r for r in free if r[0] == 15]
    assert all(r[2][0] == 'curved' and r[2][2] == 'no factor' for r in free)        # L alone forces these two
    strict = [r for r in hit if r[2] == ('curved', 'zero', 'no factor', '0', '4pi', '20pi')]
    assert len(strict) == 1
    print('ok choices: %d combinations, %d free of L, %d of those give 15 pi:' % (len(tab), len(free), len(hit)))
    for r in hit: print('     ', r[2])
    print('      L-free constants/pi seen:', sorted({int(r[0]) for r in free}))
    # one-at-a-time changes from the corrected ledger
    base = (15, 0)
    for n, v in (('no seam', (23, -16)), ('Y=2pi', (17, 0)), ('Y=pi', (16, 0)), ('factor 2 kept on dU', (15, 10)),
                 ('one PCO side only for axion exchange, dU=pi/2', (5, 0)), ('unphysical/printed theta', (11, 0)),
                 ('l_k traced', (7, 0)), ('thesis ledger', (16, -6)), ('thesis ledger with (2.155) for Y', (15, -6))):
        print('      %-48s S = %d pi %+d L' % (n, *v))
    assert -1+1-1+16 == 15 and 2+2-10 == -6        # thesis with its own (2.155): constant 15 pi, L survives
    assert -1+2-1+16 == 16


# ---------------------------------------------------------------- 6. two sign slips in the printed theta row cancel
def printed_signs():
    i = sp.I
    # (2.186): -i pi[4 I - 1], A2 = 8 I + const removed by kappa^1, so the bracket is A2/2 - 1 and N_theta = -i pi/2
    Nth = -i*pi/2
    assert sp.solve(sp.Eq(Nth*sp.Symbol('A'), -i))[0] == 2/pi                      # (2.64) means A = +2/pi
    assert sp.simplify(-2*sp.sqrt(2)/(sp.sqrt(2)*pi)+2/pi) == 0                    # (2.57) means A = -2/pi
    dV = pi
    # measure: det(1+h)^-1 = 1 - 16 dV, in A=+2/pi units; flipping dtau gives +16 pi in A=-2/pi units
    assert -(-16*dV) == 16*pi
    print('ok printed theta row: opposite sign conventions in (2.57),(2.64) offset the sign in (2.31)')


if __name__ == '__main__':
    for f in (requirement, lk_term, gauge_coefficients, scaling, wall, choices, printed_signs): f()
