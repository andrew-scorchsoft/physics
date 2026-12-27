"""Pair spin >= 4 part: is it transverse (gauge safe)?  Does its trace vanish, change sign, or cancel?"""
from two_kick import *
from numpy.polynomial.legendre import leggauss
m = 1.
def sphere(nt=40, nph=16):
    c, w = leggauss(nt); ph = 2*np.pi*np.arange(nph)/nph
    s = np.sqrt(1 - c*c)
    n = np.array([[s[i]*np.cos(a), s[i]*np.sin(a), c[i]] for i in range(nt) for a in ph])
    return n, np.repeat(w, nph)*2*np.pi/nph, c, w, nph
n, w, c, wc, nph = sphere()
# projector on l = 0..2 (3 would vanish by symmetry): kernel sum (2l+1)/(4 pi) P_l(n.n')
nn = n @ n.T
K = (1 + 3*nn + 5*(3*nn**2 - 1)/2 + 7*(5*nn**3 - 3*nn)/2)/(4*np.pi)

def amp(E, e1, kk, xi, full=False):
    p1, p2 = kicks(E, e1, kk)
    X = []
    for v in n:
        q, k = pair(E, m, v)
        x = exchange(p1, p2, q, k, m, xi)[0]
        if full: x = x + seagull_tensor(q, k, m)
        X.append(x)
    X = np.array(X)
    return p1, p2, X, X - np.einsum('ij,j,jabcd->iabcd', K, w, X)

def traces(X, F1, F2):
    A = np.einsum('iabcd,cdgh->iabgh', X, F2, optimize=True)
    A = np.einsum('iabgh,abef->iefgh', A, F1, optimize=True)
    return np.einsum('iefgh,iefgh->i', A, X)

if __name__ == '__main__':
    print('1. transversality p1^a X_ab,cd: size relative to X')
    for xi in (0, .3):
        p1, p2, X, X4 = amp(2.9, 1.2, 3.1, xi, full=(xi == 0))
        for name, Y in (('all spins', X), ('spin>=4', X4)):
            t = np.einsum('a,iabcd->ibcd', eta@p1, Y)
            print(f'   xi={xi} {name}: {np.abs(t).max()/np.abs(Y).max():.1e}')
    X0 = amp(2.9, 1.2, 3.1, 0)[3]; X1 = amp(2.9, 1.2, 3.1, 0, True)[3]
    print('   seagull contributes to spin>=4 at', np.abs(X0 - X1).max()/np.abs(X0).max())

    print('2. trace over spin>=4: integral, integral of |.|, min, max;  columns for several responses')
    resp = {'Einstein f0=-f2/2': lambda Q: (1/Q, -.5/Q), 'pure spin 2': lambda Q: (1/Q, 0),
            'pure spin 0': lambda Q: (0, 1/Q), 'f0=-2 f2 (no static pull)': lambda Q: (1/Q, -2/Q),
            'tuned to this mass': lambda Q: (1/Q, -2/Q*(4 + Q)**2/(4 - 2*Q)**2)}
    for E, e1, kk in ((2.9, 1.2, 3.1), (2.2, 2.0, 2.05), (6., 3., 3.2), (2.5, 1.25, 6.)):
        p1, p2, X, X4 = amp(E, e1, kk, 0)
        Q1, Q2 = dot(p1, p1), dot(p2, p2)
        print(f'   E={E} Q1^2={Q1:.3f} Q2^2={Q2:.3f}')
        for name, g in resp.items():
            a, b = g(Q1), g(Q2)
            t = traces(X4, F(p1, *a), F(p2, *b))
            print(f'      {name:28s} int={w@t: .3e} int|.|={w@abs(t): .3e} min={t.min(): .2e} max={t.max(): .2e} cc={pole_coeff(Q1,m,0,*a)*pole_coeff(Q2,m,0,*b): .2e}')
    print('3. best cancellation: is there any (f2,f0)@p1,(f2,f0)@p2 with zero trace at every angle?')
    # trace is bilinear: t(n) = sum f_i f_j t_ij(n); smallest singular value of the 4 functions t_ij
    for E, e1, kk in ((2.9, 1.2, 3.1), (2.2, 2.0, 2.05), (6., 3., 3.2)):
        p1, p2, X, X4 = amp(E, e1, kk, 0)
        T = np.array([traces(X4, F(p1, *a), F(p2, *b)) for a in ((1, 0), (0, 1)) for b in ((1, 0), (0, 1))])
        T = T[:, ::nph]
        s = np.linalg.svd(T/np.linalg.norm(T, axis=1)[:, None], compute_uv=False)
        print('   singular values', s)
