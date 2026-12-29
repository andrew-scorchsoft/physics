"""Theorem C, step 2: exact enumeration of all sign patterns on an m x m chequer (phi_c = 1 on each cell).
Checks bounds (i) and (ii) for every pattern, every ordered set T, and several interior pairs."""
import numpy as np, itertools
def solve(mu, h, i0=0, j0=0):
    """G(p,.) for piecewise constant mu[...,i,j] on fine cells: 2 G_uv = -mu G, G = 1/2 on the light cone (Goursat, 2nd order)."""
    n, k = mu.shape[-2], mu.shape[-1]
    G = np.full(mu.shape[:-2]+(n-i0+1, k-j0+1), .5)
    for i in range(n-i0):
        for j in range(k-j0):
            a = mu[..., i+i0, j+j0]*h*h/8
            G[..., i+1, j+1] = ((G[..., i+1, j]+G[..., i, j+1])*(1-a) - G[..., i, j]*(1+a))/(1+a)
    return G
def run(m, side, mu0, A, sub):
    pats = np.array(list(itertools.product([-1, 1], repeat=m*m)), float).reshape(-1, m, m)
    def GG(s, i0=0, j0=0):
        mu = mu0 + A*np.repeat(np.repeat(pats, s, 1), s, 2)
        return solve(mu, side/m/s, i0*s, j0*s)
    # Richardson for end values
    def end(i0, j0, i1, j1):
        f = lambda s: GG(s, i0, j0)[:, (i1-i0)*s, (j1-j0)*s]
        return (4*f(2*sub)-f(sub))/3
    V, v = side**2, side**2/m**2
    from scipy.special import j0 as J0
    g = lambda U: .5*J0(np.sqrt(2*mu0*np.maximum(U, 0)))
    B = .5
    worst1 = 0
    for (i0, j0_, i1, j1) in [(0,0,m,m),(0,0,m-1,m),(1,0,m,m),(1,1,m,m),(0,1,m-1,m)]:
        E = end(i0, j0_, i1, j1); W = side**2*(i1-i0)*(j1-j0_)/m**2
        lhs = np.mean((E-g(W))**2); rhs = B*B*np.expm1(2*A*A*B*B*v*V); worst1 = max(worst1, lhs/rhs)
    E = end(0, 0, m, m)
    # ordered T: strictly increasing in both indices
    x, w = np.polynomial.legendre.leggauss(6); x = (x+1)/2; w = w/2; a = side/m
    worst2 = 0; out = []
    cells = list(itertools.product(range(m), range(m)))
    Ts = [()]
    for j in range(1, m+1):
        Ts += [tuple(zip(r, c)) for r in itertools.combinations(range(m), j) for c in itertools.combinations(range(m), j)]
    U, Vv = np.meshgrid(x, x, indexing='ij'); ww = np.outer(w, w).ravel()*a*a; U = U.ravel(); Vv = Vv.ravel()
    for T in Ts:
        s = np.ones(len(pats))
        for c in T: s = s*pats[:, c[0], c[1]]
        Gh = np.mean(E*s)
        if not T: main = g(V)
        else:
            pu = (T[0][0]+U)*a; pv = (T[0][1]+Vv)*a; f = g(pu*pv)*ww
            for c in T[1:]:
                qu = (c[0]+U)*a; qv = (c[1]+Vv)*a
                f = (f[:, None]*g((qu[None]-pu[:, None])*(qv[None]-pv[:, None]))).sum(0)*ww; pu, pv = qu, qv
            main = (-A)**len(T)*(f*g((side-pu)*(side-pv))).sum()
        bd = (A*B)**len(T)*B*v**len(T)*np.expm1(A*A*B*B*v*V/2)
        r = abs(Gh-main)/bd; worst2 = max(worst2, r)
    print(f"m={m} side={side} mu0={mu0} A={A}: worst lhs/rhs  (i) {worst1:.3f}   (ii) {worst2:.3f}  over {len(Ts)} sets T")
for m, sub in [(1, 24), (2, 16), (3, 10)]:
    for side in (.7, 2., 4.):
        for mu0, A in [(0., 1.), (1., 1.), (1., .3), (3., 2.)]:
            run(m, side, mu0, A, sub)
