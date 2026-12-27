"""Two-kick pair amplitudes from the action itself, for a Dirac particle, light and a Proca particle.

Referee's code. Shares nothing with ../scripts. Signature (+,-,-,-).
Method: write the action as psibar K[g] psi (or A K[g] A), expand K = S0 + S1 + S2 in the metric
g = eta + h, and use X = S2(h1,h2) - S1(h1) S0^-1 S1(h2) - S1(h2) S0^-1 S1(h1) between on-shell states.
h is a general symmetric matrix with lower indices.
"""
import numpy as np
eta = np.diag([1., -1, -1, -1])
s0 = np.eye(2); sg = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
Z = np.zeros((2, 2))
gam = np.array([np.block([[s0, Z], [Z, -s0]])] + [np.block([[Z, s], [-s, Z]]) for s in sg]).astype(complex)  # upper index
I4 = np.eye(4)
g3 = np.zeros((4, 4, 4, 4, 4), complex)      # antisymmetrised product, upper indices
import itertools
for a, b, c in itertools.permutations(range(4), 3):
    for perm, sign in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((1,0,2),-1),((0,2,1),-1),((2,1,0),-1)]:
        t = [(a, b, c)[i] for i in perm]
        g3[a, b, c] += sign * gam[t[0]] @ gam[t[1]] @ gam[t[2]] / 6
basis = []                                     # 10 symmetric h_ab, orthonormal as matrices
for a in range(4):
    for b in range(a, 4):
        m = np.zeros((4, 4)); m[a, b] = m[b, a] = 1 / np.sqrt(2) if a != b else 1.
        basis.append(m)
basis = np.array(basis)
sl = lambda p: np.einsum('...m,mij->...ij', p @ eta, gam)
dot = lambda a, b: np.einsum('...m,mn,...n->...', a, eta, b)

# ---------- Dirac ----------
class Dirac:
    ns = 4
    def __init__(s, m): s.m = m; s.dimS = 4
    def S1(s, h, kout, kin):                  # h: (H,4,4) -> (...,H,4,4)
        K = (kout + kin) / 2
        A = sl(K) - s.m * I4
        tr = np.einsum('hab,ab->h', h, eta)
        hU = np.einsum('hab,ac->hcb', h, eta)  # h^c_b, contracted with gam_c = eta gam
        gl = np.einsum('ab,bij->aij', eta, gam)
        T = np.einsum('hcb,cij,...b->...hij', np.einsum('hab,ac->hcb', h, np.eye(4)), gam, K)
        return 0.5 * np.einsum('h,...ij->...hij', tr, A) - 0.5 * T
    def S2(s, h1, h2, p1, p2, kout, kin, spin=True):
        K = (kout + kin) / 2; A = sl(K) - s.m * I4
        t1 = np.einsum('hab,ab->h', h1, eta); t2 = np.einsum('hab,ab->h', h2, eta)
        hh = np.einsum('xab,bc,ycd->xyad', h1, eta, h2)
        out = np.einsum('xy,...ij->...xyij', np.outer(t1, t2) / 4 - np.einsum('xyad,ad->xy', hh, eta) / 2, A)
        G = lambda h: np.einsum('...ab,aij,mb->...ijm', h, gam, np.eye(4))
        sym = hh + np.einsum('xyad->xyda', hh)
        M = -0.25 * (np.einsum('x,yab->xyab', t1, h2) + np.einsum('y,xab->xyab', t2, h1)) + 3 / 8 * sym
        out = out + np.einsum('xyab,aij,...b->...xyij', M, gam, K)
        if spin:  # (i/16) h^d_m d_n h_dr gamma^[m gamma^n gamma^r], d_n -> -i p_n
            w = (np.einsum('xma,ab,yrb,n->xymnr', h1, eta, h2, -1j * eta @ p2)
                 + np.einsum('yma,ab,xrb,n->xymnr', h2, eta, h1, -1j * eta @ p1))
            out = out + 1j / 16 * np.einsum('xymnr,mnrij->xyij', w, g3)
        return out
    def prop(s, l): return (sl(l) + s.m * I4) / (dot(l, l) - s.m**2)[..., None, None]
    def out1(s, q):                            # ubar for two spins: (...,2,4), polynomial in q
        E = q[..., :1, None]
        chi = np.eye(4)[:2] @ gam[0]
        return np.einsum('sa,...ab->...sb', chi, sl(q) + s.m * I4) / np.sqrt(E + s.m)
    def in2(s, qp):                            # v for two spins: (...,4,2). chi^c so that rotations act as sigma
        E = qp[..., :1, None]
        # v(q') = (-q'slash + m) (0, chi) / sqrt(E+m), chi = i sigma2 e_s (transforms like the conjugate spin)
        low = np.zeros((4, 2), complex); low[2:] = 1j * sg[1]
        return np.einsum('...ab,bs->...as', -sl(qp) + s.m * I4, low) / np.sqrt(E + s.m)

# ---------- vector fields ----------
class Vector:
    """L = -1/4 sqrt(-g) g g F F + (m^2/2) sqrt(-g) g A A.  A_mu lower. A = eps e^{-ikx}."""
    def __init__(s, m): s.m = m
    @staticmethod
    def Fm(k):                                 # F_{ab} = -i(k_a A_b - k_b A_a); returns (...,a,b,c): coefficient of A_c
        kl = k @ eta; d = np.eye(4)
        return np.einsum('...a,bc->...abc', kl, d) - np.einsum('...b,ac->...abc', kl, d)

    def S1(s, h, kout, kin):
        tr = np.einsum('hab,ab->h', h, eta); hu = -np.einsum('am,hmn,nb->hab', eta, h, eta)  # delta g^{ab}
        Fo, Fi = s.Fm(kout), s.Fm(kin)
        FF = lambda A, B: -0.5 * np.einsum('hac,bd,...abm,...cdn->...hmn', A, B, Fo, Fi, optimize=True)
        r = 2 * FF(hu, eta) + np.einsum('h,...hmn->...hmn', tr / 2, FF(np.array([eta] * len(h)), eta))
        return r + s.m**2 * (hu + tr[:, None, None] / 2 * eta)
    def S2(s, h1, h2, p1, p2, kout, kin, spin=True):
        t1 = np.einsum('hab,ab->h', h1, eta); t2 = np.einsum('hab,ab->h', h2, eta)
        u1 = -np.einsum('am,hmn,nb->hab', eta, h1, eta); u2 = -np.einsum('am,hmn,nb->hab', eta, h2, eta)
        hh = np.einsum('xab,bc,ycd->xyad', h1, eta, h2); sym = hh + np.einsum('xyad->xyda', hh)
        uu = np.einsum('am,xymn,nb->xyab', eta, sym, eta)
        vol = np.outer(t1, t2) / 4 - np.einsum('xyad,ad->xy', hh, eta) / 2
        # inverse metric G = eta + u1 + u2 + uu, volume 1 + t1/2 + t2/2 + vol
        G11 = uu + 0.5 * (np.einsum('x,yab->xyab', t1, u2) + np.einsum('y,xab->xyab', t2, u1)) # first-slot pieces
        Fo, Fi = s.Fm(kout), s.Fm(kin)
        W = (2 * np.einsum('xyac,bd->xyabcd', G11, eta) + np.einsum('xac,ybd->xyabcd', u1, u2)
             + np.einsum('yac,xbd->xyabcd', u2, u1) + np.einsum('xy,ac,bd->xyabcd', vol, eta, eta))
        r = -0.5 * np.einsum('xyabcd,...abm,...cdn->...xymn', W, Fo, Fi, optimize=True)
        return r + s.m**2 * (G11 + vol[..., None, None] * eta)
    def prop(s, l):
        l2 = dot(l, l)[..., None, None]
        # S0^{mn} = -(l^2 eta - l l) + m^2 eta  (acts on lower-index A). m=0: add gauge fixing -l l
        S = -(l2 * eta - np.einsum('...a,...b->...ab', l, l)) + s.m**2 * eta
        if s.m == 0: S = -l2 * eta + 0 * S
        return np.linalg.inv(S)
    def pol(s, q):                             # lower-index polarisations (...,3,4) from rest-frame e_i
        E = q[..., 0]; v = q[..., 1:]; d = np.eye(3)
        if s.m == 0:                           # transverse projector, polynomial in n
            v = v / E[..., None]
            e = np.zeros(q.shape[:-1] + (3, 4), q.dtype); e[..., 1:] = d - np.einsum('...i,...j->...ij', v, v)
        else:
            e = np.zeros(q.shape[:-1] + (3, 4), q.dtype); e[..., 0] = v / s.m
            e[..., 1:] = d + np.einsum('...i,...j->...ij', v, v) / (s.m * (E + s.m))[..., None, None]
        return e @ eta
    def out1(s, q): return s.pol(q)
    def in2(s, qp): return np.swapaxes(s.pol(qp), -1, -2)

def amp(mat, n, M, p1, p2, h1=basis, h2=basis, contact=True, exch=True, spin=True, cc=1.0):
    """X[..., s, s', x, y] at pair direction n (may be complex)."""
    E = M / 2; k = np.sqrt(E**2 - mat.m**2)
    q = np.concatenate([np.full(n.shape[:-1] + (1,), E, n.dtype), k * n], -1); qp = q * np.array([1, -1, -1, -1])
    kin = -qp; L = mat.out1(q); R = mat.in2(qp)
    r = 0
    if exch:
        for (ha, pa, hb, pb, o) in [(h1, p1, h2, p2, 'xy'), (h2, p2, h1, p1, 'yx')]:
            l = q - pa
            r = r - np.einsum('...si,...xij,...jk,...ykl,...lt->...st' + o, L, mat.S1(ha, q, l), mat.prop(l), mat.S1(hb, l, kin), R, optimize=True)
    if contact:
        r = r + cc * np.einsum('...si,...xyij,...jt->...stxy', L, mat.S2(h1, h2, p1, p2, q, kin, spin), R, optimize=True)
    return r

def shift(p, xi):
    pl = eta @ p; xl = eta @ xi               # h_ab = d_a xi_b + d_b xi_a
    return -1j * (np.outer(pl, xl) + np.outer(xl, pl))
def lie(p1, xi, p2, h):                       # Lie derivative of h2 along xi: total momentum p1+p2
    a = -1j * (xi @ eta @ p2) * h
    d = -1j * np.outer(eta @ p1, xi)          # d_a xi^c
    return a + d @ h + (d @ h).T

def Fmat(p, f2, f0):
    """F in the 10-dim basis (8 pi G = 1), for kick p spacelike: contracts T^{ab} F_{ab,cd} T^{cd}; h-basis pairs with T."""
    Q2 = -dot(p, p); pl = eta @ p
    th = -(eta + np.outer(pl, pl) / Q2)       # positive on spatial transverse directions (mostly plus sign)
    P1 = 0.5 * (np.einsum('ac,bd->abcd', th, th) + np.einsum('ad,bc->abcd', th, th))
    Pt = np.einsum('ab,cd->abcd', th, th)
    F = (f2 * (P1 - Pt / 3) - f0 / 6 * Pt) / Q2
    return np.einsum('xab,abcd,ycd->xy', basis, np.einsum('abcd->abcd', F), basis)

def tfun(X, Xb, F1, F2):  # sum over spins Tr F1 X F2 X^+. X index = coefficient of h in the action, i.e. contracted T
    return np.einsum('...stxy,xu,yv,...stuv->...', X, F1, F2, Xb, optimize=True)

# ---------- angular momentum ----------
from scipy.special import sph_harm_y
def Jmats(j):
    m = np.arange(j, -j - 1, -1); Jz = np.diag(m).astype(complex)
    Jp = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1).astype(complex)
    return np.array([(Jp + Jp.conj().T) / 2, (Jp - Jp.conj().T) / 2j, Jz])
class JProj:
    """Projector on total J <= Jmax, by diagonalising J^2 on Y_LM x spins. No Clebsch-Gordan tables."""
    def __init__(s, spinor, Jmax=2, nth=60):
        S1 = sg / 2 if spinor else np.array([[[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], [[0, 0, 1j], [0, 0, 0], [-1j, 0, 0]], [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]]])
        ds = S1.shape[1]; Id = np.eye(ds)
        # amplitude index s: out particle. Component <s s'|: for spinors chi^+ .. (i sigma2 chi*) so M -> U M U^+ on (s, sigma-index)
        Lmax = Jmax + (1 if spinor else 2)
        x, w = np.polynomial.legendre.leggauss(nth); ph = np.arange(2 * nth) * np.pi / nth
        th = np.arccos(x); TH, PH = np.meshgrid(th, ph, indexing='ij')
        s.n = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], -1).reshape(-1, 3)
        s.w = np.repeat(w, 2 * nth) * np.pi / nth
        LM = [(l, m) for l in range(Lmax + 1) for m in range(l, -l - 1, -1)]
        Y = np.array([sph_harm_y(l, m, TH, PH).reshape(-1) for l, m in LM])
        nL = len(LM); JL = np.zeros((3, nL, nL), complex); i = 0
        for l in range(Lmax + 1):
            JL[:, i:i + 2 * l + 1, i:i + 2 * l + 1] = Jmats(l); i += 2 * l + 1
        SS = np.array([np.kron(a, Id) + np.kron(Id, a) for a in S1])
        J = np.array([np.kron(JL[a], np.eye(ds * ds)) + np.kron(np.eye(nL), SS[a]) for a in range(3)])
        ev, U = np.linalg.eigh(sum(a @ a for a in J))
        U = U[:, ev < Jmax * (Jmax + 1) + 0.5]
        # column of U -> function on sphere with two spin indices
        s.B = np.einsum('LstA,Ln->nstA', U.reshape(nL, ds, ds, -1), Y)
        s.ds = ds
    def low(s, X):
        c = np.einsum('nstA,n,nst...->A...', s.B.conj(), s.w, X, optimize=True)
        return np.einsum('nstA,A...->nst...', s.B, c, optimize=True)
