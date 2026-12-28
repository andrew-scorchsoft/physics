"""Referee 3, step (iii) of the proof of Theorem 2: do the finite modular Hamiltonians K_n(u) rise to K(u) for a wave that reaches the edge?
No lattice. One radial channel, R = 1, n modes smeared with b_j = r^(l+1) (1-r^2)^j for j = 2..n+1, which vanish at the edge.
The Minkowski two-point functions of those modes are exact Gamma functions (Sonine and Weber-Schafheitlin integrals).
Then the logarithmic cut-off: K(u - chi u) |ln delta| settles, so K(u - chi u) goes to zero.
Needs mpmath. A few seconds."""
from mpmath import mp, mpf, gamma, matrix, eigsy, log, sqrt, pi, diag, beta as Beta
import sys
mp.dps = 90

def modular(l, n):
    """M and N with K_n(u) = c.M.c for a field displacement u and c.N.c for a momentum one, c_j = int b_j u"""
    js = range(2, n+2)
    # Hankel transform of b_j at k: 2^j j! k^(-j-1/2) J_(l+3/2+j)(k)
    def ws(a, b, s):            # int_0^oo J_a J_b t^-s dt
        return gamma(s)*gamma((a+b-s+1)/2)/(mpf(2)**s*gamma((-a+b+s+1)/2)*gamma((a+b+s+1)/2)*gamma((a-b+s+1)/2))
    h = mpf(1)/2
    pre = lambda i, j: mpf(2)**(i+j)*gamma(i+1)*gamma(j+1)
    mat = lambda p: matrix([[pre(i, j)*ws(l+3*h+i, l+3*h+j, i+j+1-p) for j in js] for i in js])   # weight k^p dk
    G = matrix([[Beta(l+3*h, i+j+1)/2 for j in js] for i in js])   # overlaps, the symplectic form
    X, P = mat(-1)/2, mat(1)/2
    L = mp.cholesky(G); Li = L**-1
    X, P = Li*X*Li.T, Li*P*Li.T                                    # canonical pairs
    ex, U = eigsy(X); sx = U*diag([sqrt(e) for e in ex])*U.T; sxi = U*diag([1/sqrt(e) for e in ex])*U.T
    e2, V = eigsy(sx*P*sx); nu = [sqrt(e) for e in e2]             # symplectic eigenvalues
    g = [log((v+h)/(v-h)) for v in nu]
    M = sxi*V*diag([v*q/2 for v, q in zip(nu, g)])*V.T*sxi
    N = sx*V*diag([q/(2*v) for v, q in zip(nu, g)])*V.T*sx
    return Li, M, N, min(nu)

def test(l, ns):
    # u = r^(l+1): smooth, not zero at the edge. c_j = int r^(2l+2) (1-r^2)^j
    a = l*(l+1)
    Kphi = pi*((l+1)**2+a)*(mpf(1)/(2*l+1)-mpf(1)/(2*l+3))/2       # 2 pi int beta (u'^2 + lam u^2/r^2)/2
    Kpi = pi*(mpf(1)/(2*l+3)-mpf(1)/(2*l+5))/2
    print("l =", l, "  exact K(u): field %s, momentum %s" % (mp.nstr(Kphi, 8), mp.nstr(Kpi, 8)))
    for n in ns:
        Li, M, N, low = modular(l, n)
        c = Li*matrix([Beta(l+mpf(3)/2, j+1)/2 for j in range(2, n+2)])
        f, p = (c.T*M*c)[0], (c.T*N*c)[0]
        print("  n = %2d  K_n/K field %s  momentum %s   (smallest symplectic eigenvalue - 1/2 = %s)"
              % (n, mp.nstr(f/Kphi, 8), mp.nstr(p/Kpi, 8), mp.nstr(low-mpf(1)/2, 3)))
test(2, (1, 2, 4, 8, 16, 24))
test(5, (1, 2, 4, 8, 16, 24))

print("cut-off that falls like a logarithm between delta and delta^2 from the edge, u = r^3, l = 2")
mp.dps = 25
for d in ("1e-2", "1e-4", "1e-8", "1e-16"):
    d = mpf(d); L = log(1/d)
    chi = lambda s: 1 if s >= d else (0 if s <= d*d else log(s/d**2)/L)
    dchi = lambda s: 1/(s*L) if d*d < s < d else 0
    def g(s):                       # density of K(u - chi u) at distance s from the edge
        r = 1-s; h = 1-chi(s)
        return pi*(1-r*r)/2*((3*r**2*h + r**3*dchi(s))**2 + 6*r**4*h**2)
    v = mp.quad(g, [0, d*d]) + mp.quad(lambda t: g(mp.exp(t))*mp.exp(t), mp.linspace(2*log(d), log(d), 9))
    print("  delta = %-7s K(u - chi u) = %s   times |ln delta|/pi = %s" % (mp.nstr(d, 2), mp.nstr(v, 6), mp.nstr(v*L/pi, 6)))
