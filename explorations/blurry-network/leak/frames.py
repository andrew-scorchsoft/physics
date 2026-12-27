"""Self-energy tensor when the two internal legs are cut off in frames u, u':
f_u(k) = exp(-((u.k)^2-k^2)/Lambda^2).   Units: 'X' below is the time/space split
xi (Collins et al. definition) divided by g^2/(6 pi^2).  Massless fermion.

Pi_2(p) = T_{mu nu} p^mu p^nu,  xi = 2 (T_00 + T_ii/3).

Method B  real-time Schwinger parameters: Gaussian k-integral done exactly.
Method C  momentum space: radial integral done exactly, angular integral on a
          contour that passes the light cone on the Feynman side.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
eta = np.diag([1., -1, -1, -1])
NORM = 6*np.pi**2
def u_(r, axis=3):
    v = np.zeros(4); v[0] = np.cosh(r); v[axis] = np.sinh(r); return v
def Q_(u):                       # lower-index form: k^T Q k = (u.k)^2 - k^2
    l = eta@u; return np.outer(l, l)-eta

def T_schwinger(u1, u2, n=80, m=48, phi=0.7):
    """s_j = S*(x, 1-x), S = exp(t) e^{-i phi}: rotated a little off the real
    axis towards -i (allowed while Re A > 0), phi=0 would be strictly real time."""
    Q1, Q2 = Q_(u1), Q_(u2)
    x, wx = leggauss(m); x = (x+1)/2; wx = wx/2
    # split x more finely near ends
    x = np.concatenate([x**2/2, 1-x**2/2]); wx = np.concatenate([wx*np.sqrt(2*x[:m]), ]*2)
    te = np.linspace(-26, 26, 27); g, wg = leggauss(12)
    t = np.concatenate([(b-a)/2*g+(a+b)/2 for a, b in zip(te[:-1], te[1:])])
    wt = np.concatenate([(b-a)/2*wg for a, b in zip(te[:-1], te[1:])])
    S = np.exp(t)[:, None]*np.exp(-1j*phi); X = x[None, :]
    A1 = Q1-1j*(S*X)[..., None, None]*eta
    A2 = Q2-1j*(S*(1-X))[..., None, None]*eta
    A = A1+A2; Ai = np.linalg.inv(A)
    # det^{-1/2}: branch by eigenvalues of A (each stays off the negative axis)
    ev = np.linalg.eigvals(A)
    d = np.prod(np.sqrt(ev), axis=-1)
    B = A1@Ai@A2
    tr = np.einsum('ab,...ba', eta, Ai)
    M = -(A2@Ai@eta@Ai@A1)-0.5*tr[..., None, None]*B
    M = (M+np.swapaxes(M, -1, -2))/2
    J = (np.exp(-1j*phi)*np.exp(t))[:, None]*S     # ds1 ds2 = S dS dx, dS = S dt
    integ = (J*wt[:, None]*wx[None, :]/d)[..., None, None]*M
    # invariant part is log divergent; keep the eta-traceless part only
    T = 4j/(16*np.pi**2)*integ.sum((0, 1))
    return T-eta*np.einsum('ab,ab', eta, T)/4
def T_ray(u1, u2, delta=0.12, nc=400, nz=64, na=8):
    """Method C.  u1,u2 in the (0,3) plane."""
    Q1, Q2 = Q_(u1), Q_(u2); Q = Q1+Q2
    te = np.linspace(0, np.pi, 41); g, wg = leggauss(24)
    t = np.concatenate([(b-a)/2*g+(a+b)/2 for a, b in zip(te[:-1], te[1:])])
    wt = np.concatenate([(b-a)/2*wg for a, b in zip(te[:-1], te[1:])])
    chi = t-1j*delta*np.sin(2*t); jac = 1-2j*delta*np.cos(2*t)
    ce = np.linspace(-1, 1, 11); g, wg = leggauss(16)
    c = np.concatenate([(b-a)/2*g+(a+b)/2 for a, b in zip(ce[:-1], ce[1:])])
    wc = np.concatenate([(b-a)/2*wg for a, b in zip(ce[:-1], ce[1:])])
    ph = 2*np.pi*np.arange(na)/na
    s = np.sqrt(1-c**2)
    n = np.zeros((len(t), len(c), na, 4), complex)
    n[..., 0] = np.cos(chi)[:, None, None]
    n[..., 1] = np.sin(chi)[:, None, None]*(s[:, None]*np.cos(ph))[None]
    n[..., 2] = np.sin(chi)[:, None, None]*(s[:, None]*np.sin(ph))[None]
    n[..., 3] = np.sin(chi)[:, None, None]*c[None, :, None]
    W = (np.sin(chi)**2*jac*wt)[:, None, None]*(wc[:, None]*2*np.pi/na)[None]
    nn = np.einsum('...a,ab,...b', n, eta, n); q = np.einsum('...a,ab,...b', n, Q, n)
    nl = n@eta
    # d_mu v^l = f [ delta^l_mu/k^2 - 2 k^l k_mu/k^4 - 2 k^l (Q_j k)_mu/k^2 ]
    def parts(Qj):
        a = np.eye(4)[None, None, None]/nn[..., None, None]-2*np.einsum('...l,...m->...lm', n, nl)/nn[..., None, None]**2
        b = -2*np.einsum('...l,...m->...lm', n, n@Qj)/nn[..., None, None]
        return a, b
    a1, b1 = parts(Q1); a2, b2 = parts(Q2)
    pr = lambda x, y: np.einsum('...lm,lk,...kn->...mn', x, eta, y)
    a = pr(a1, a2); b = pr(a1, b2)+pr(b1, a2); cc = pr(b1, b2)
    I = -0.5*np.log(q)[..., None, None]*a+b/(2*q[..., None, None])+cc/(2*q[..., None, None]**2)
    T = 4j/(16*np.pi**4)*0.5*np.einsum('abc,abcmn->mn', W, I)
    T = (T+T.T)/2
    return T-eta*np.einsum('ab,ab', eta, T)/4
def split(T): return 2*(T[0, 0]+(T[1, 1]+T[2, 2]+T[3, 3])/3)*NORM
def alphabeta(T, w):
    """T = al (u u + u' u') + be (u u' + u' u) + ga eta in the centre frame
    u=(ch,0,0,sh), u'=(ch,0,0,-sh), w = cosh(2r)."""
    r = np.arccosh(w)/2; ch2, sh2 = np.cosh(r)**2, np.sinh(r)**2
    ga = -T[1, 1]
    P = (T[0, 0]-ga)/(2*ch2)              # al + be
    N = (T[3, 3]+ga)/(2*sh2) if sh2 > 1e-12 else np.nan   # al - be
    return (P+N)/2, (P-N)/2, ga
if __name__ == '__main__':
    np.set_printoptions(precision=6, suppress=True, linewidth=140)
    print('same frame at rest (formula says 2):')
    for phi in (1.2, .7, .2): print('  Schwinger phi', phi, split(T_schwinger(u_(0), u_(0), phi=phi)))
    for d in (.05, .1, .2): print('  ray delta', d, split(T_ray(u_(0), u_(0), delta=d)))
    print('same frame, boosted by r: expected 2(1+4/3 sinh^2 r)')
    for r in (.3, .6, 1.):
        print(r, 2*(1+4/3*np.sinh(r)**2), split(T_schwinger(u_(r), u_(r), phi=.1)), split(T_ray(u_(r), u_(r), delta=.03)))
    print('legs in frames +r and -r')
    for r in (.2, .5, 1., 1.5):
        a, b = T_schwinger(u_(r), u_(-r), phi=.1), T_ray(u_(r), u_(-r), delta=.03)
        print(r, split(a), split(b))
