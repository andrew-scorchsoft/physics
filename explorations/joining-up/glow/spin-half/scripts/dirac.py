"""Two gravity kicks p1, p2 make a Dirac pair (mass m = 1 unless given).  Library, used by check.py and size.py.

Metric here is (+,-,-,-), the usual one for spinors.  g = eta + h, h = 2 phi, and phi couples to -T.
Action: S = int e [ (i/2) psibar gamma^a e_a^mu (D_mu psi) + h.c. - m psibar psi ], symmetric vierbein e_a^mu = 1 - h/2 + 3hh/8.
The spin connection enters first at order hh, as (i/16) h_dc d_a h^d_b psibar gamma^[c gamma^a gamma^b] psi.
Everything is built in the pair's rest frame.  Pair spin state = 2 x 2 matrix, so 4 numbers per direction.
"""
import numpy as np, itertools
from scipy.special import sph_harm_y
I2 = np.eye(2); s = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex); Z = np.zeros((2, 2))
gU = np.array([np.block([[I2, Z], [Z, -I2]])]+[np.block([[Z, a], [-a, Z]]) for a in s])   # gamma^a
eta = np.diag([1., -1, -1, -1]); gL = np.einsum('ab,bij->aij', eta, gU); I4 = np.eye(4)
def perm_sign(p): return np.linalg.det(np.eye(3)[list(p)])
g3 = np.zeros((4, 4, 4, 4, 4), complex)                                                     # gamma^[c a b], upper
for p in itertools.permutations(range(3)):
    o = np.einsum('aij,bjk,ckl->abcil', gU, gU, gU); g3 += perm_sign(p)*np.transpose(o, tuple(p)+(3, 4))/6
dot = lambda a, b: a @ eta @ b
low = lambda T: np.einsum('ia,ab,bj->ij', eta, T, eta)
slash = lambda k: np.einsum('...a,aij->...ij', k, gL)                                       # k upper
def V1(kout, kin, m):
    """one-kick vertex as a tensor: coefficient of phi_{mu nu} (indices up), shape [n,4,4,spin,spin]; h = 2 phi"""
    K = kout+kin; N = len(K)
    gk = np.einsum('aij,nb->nabij', gU, K); gk = gk+gk.transpose(0, 2, 1, 3, 4)              # gamma^a K^b + gamma^b K^a
    full = slash(K)/2-m*I4
    return np.einsum('ab,nij->nabij', eta, full)-gk/4
def contact(K, p1, p2, m):
    """hh vertex: coefficient of phi1_{ab} phi2_{cd}; K = q - q'.  Shape [n,4,4,4,4,spin,spin]"""
    E = eta; full = slash(K)/2-m*I4
    sy = (np.einsum('ac,bd->abcd', E, E)+np.einsum('ad,bc->abcd', E, E))/2
    c = np.einsum('abcd,nij->nabcdij', np.einsum('ab,cd->abcd', E, E)/4-sy/2, full)
    gK = np.einsum('aij,nb->nabij', gU, K)/2                                                 # gamma^a K^b / 2
    # -(1/4)(t1 h2 + t2 h1)^{ab} gK_ab + (3/8)(h1 h2 + h2 h1)^{ab} gK_ab
    c = c-(np.einsum('ab,ncdij->nabcdij', E, gK)+np.einsum('cd,nabij->nabcdij', E, gK))/4
    c = c+3/8*(np.einsum('nadij,bc->nabcdij', gK, E)+np.einsum('ncbij,ad->nabcdij', gK, E))
    # spin connection: (i/16)[h1_dc (-i p2_a) h2^d_b + h2_dc (-i p1_a) h1^d_b] gamma^[c a b]
    P1, P2 = eta@p1, eta@p2
    w = np.einsum('ac,bedij,e->abcdij', E, g3, P2)+np.einsum('ac,debij,e->abcdij', E, g3, P1)
    c = sym(c)+sym(w[None])/16
    return 4*c                                                                               # h = 2 phi on both legs
def sym(X):
    X = (X+np.swapaxes(X, 1, 2))/2
    return (X+np.swapaxes(X, 3, 4))/2
def spinors(n, w, m):
    """ubar(q) (rows) and v(q') (columns), polynomials in n.  q = (w, k n), q' = (w, -k n)"""
    k = np.sqrt(w*w-m*m); N = len(n); e = np.full((N, 1), w+0j)
    q, r = np.hstack([e, k*n]), np.hstack([e, -k*n])
    ub = np.einsum('ai,nij->naj', np.hstack([I2, Z]), slash(q)+m*I4)/np.sqrt(w+m)
    v = np.einsum('nij,jb->nib', m*I4-slash(r), np.vstack([Z, I2]))/np.sqrt(w+m)
    return q, r, ub, v
def core(q, r, p1, p2, m, with_contact=True):
    """X between spinors, [n,4,4,4,4,spin,spin], and d1, d2 with d_i = m^2 - (q - p_i)^2"""
    l1, l2 = q-p1, q-p2
    d1, d2 = [m*m-np.einsum('ni,ij,nj->n', l, eta, l) for l in (l1, l2)]
    A = np.einsum('nabij,njk,ncdkl->nabcdil', V1(q, l1, m), slash(l1)+m*I4, V1(l1, -r, m))/d1[:, None, None, None, None, None, None]
    B = np.einsum('ncdij,njk,nabkl->nabcdil', V1(q, l2, m), slash(l2)+m*I4, V1(l2, -r, m))/d2[:, None, None, None, None, None, None]
    X = A+B
    if with_contact: X = X+contact(q-r, p1, p2, m)
    return X, d1, d2
def comps(M):
    """2 x 2 matrix -> (singlet, 3 triplet) parts, normalised so that the sum of squares is the spin sum"""
    return np.stack([np.einsum('...ii', M)]+[np.einsum('...ij,ji', M, a) for a in s], -1)/np.sqrt(2)
def amp(n, w, p1, p2, m=1., with_contact=True):
    n = np.asarray(n, complex); q, r, ub, v = spinors(n, w, m); X, d1, d2 = core(q, r, p1, p2, m, with_contact)
    return comps(np.einsum('nai,nwxyzij->nwxyzaj', ub, X) @ v[:, None, None, None, None]), d1, d2
def one(n, w, m=1.):
    """<pair| T^{ab} |0> (the phi vertex), components"""
    n = np.asarray(n, complex); q, r, ub, v = spinors(n, w, m); return comps(np.einsum('nai,nwxij,njb->nwxab', ub, V1(q, -r, m), v))
# --- directions and total angular momentum -------------------------------------------------------------------------
NT, NP = 40, 20
_x, _w = np.polynomial.legendre.leggauss(NT); _ph = 2*np.pi*np.arange(NP)/NP
C, PH = [a.ravel() for a in np.meshgrid(_x, _ph, indexing='ij')]; W = (_w[:, None]*np.ones(NP)*2*np.pi/NP).ravel()
DIRS = np.stack([np.sqrt(1-C*C)*np.cos(PH), np.sqrt(1-C*C)*np.sin(PH), C], 1)
def lowJ_basis(Jmax=2):
    """orthonormal functions [k, n, 4 components] with total angular momentum <= Jmax, as coefficients on Y_LM x component"""
    LM = [(L, M) for L in range(Jmax+2) for M in range(-L, L+1)]; N = len(LM); idx = {a: i for i, a in enumerate(LM)}
    Lz = np.diag([M for _, M in LM]).astype(complex); Lp = np.zeros((N, N), complex)
    for (L, M), i in idx.items():
        if M < L: Lp[idx[L, M+1], i] = np.sqrt(L*(L+1)-M*(M+1))
    Ls = [(Lp+Lp.conj().T)/2, (Lp-Lp.conj().T)/2j, Lz]
    S = np.zeros((3, 4, 4), complex)
    for i, j, k in itertools.product(range(3), repeat=3): S[i, 1+j, 1+k] = -1j*np.linalg.det(np.eye(3)[[i, j, k]])
    J2 = sum(np.linalg.matrix_power(np.kron(Ls[i], np.eye(4))+np.kron(np.eye(N), S[i]), 2) for i in range(3))
    e, U = np.linalg.eigh(J2); keep = e < Jmax*(Jmax+1)+.5
    return LM, U[:, keep].T.reshape(-1, N, 4)
LM, BC = lowJ_basis(2); YL = np.array([sph_harm_y(L, M, np.arccos(C), PH) for L, M in LM]); BF = np.einsum('kac,an->knc', BC, YL)
def lowJ(X): return np.einsum('knc,n,nwxyzc->kwxyz', BF.conj(), W, X, optimize=True)
def highJ(X): return X-np.einsum('kwxyz,knc->nwxyzc', lowJ(X), BF, optimize=True)
def Yc(n):
    """Y_LM, L <= 3, at complex unit vectors: exact fit by polynomials of degree 3"""
    mon = lambda v: np.stack([v[:, 0]**a*v[:, 1]**b*v[:, 2]**c for a in range(4) for b in range(4-a) for c in range(4-a-b)], 1)
    return (mon(n)@np.linalg.lstsq(mon(DIRS), YL.T, rcond=None)[0]).T
# --- the response -----------------------------------------------------------------------------------------------------
def form(p, f2, f0):
    """F/(8 pi G/p^2), acting on upper-index tensors, at right angles to p"""
    P = eta@p; th = eta-np.outer(P, P)/dot(p, p)
    I = (np.einsum('ik,jl->ijkl', th, th)+np.einsum('il,jk->ijkl', th, th))/2; tt = np.einsum('ij,kl->ijkl', th, th)
    return f2*(I-tt/3)-f0/6*tt
def trace(X, F1, F2, Xc=None):
    """spin-summed Tr(F1 X F2 X+), one number per direction"""
    Xc = X.conj() if Xc is None else Xc
    N = len(X); L = np.einsum('nabcde,abij->nijcde', X, F1, optimize=True); L = np.einsum('nijcde,cdkl->nijkle', L, F2, optimize=True)
    return np.einsum('ne,ne->n', L.reshape(N, -1), Xc.reshape(N, -1))
def kicks(w, w1, k): return np.array([w1, 0, 0, k]), np.array([2*w-w1, 0, 0, -k])
def A(Q2, f2, f0, m=1.):
    """pull of the particle on its twin with one real line, spins summed.  Small Q: 8 m^4 x (4 f2 - f0)/6"""
    return (4*m*m+Q2)/6*(f2*(8*m*m-3*Q2)-2*m*m*f0)
