"""Check 4, "What this edge is" (Step 3 of version 3), without Lemmas 1 to 3.

Along a null generator in vacuum, sqrt(area) is linear in affine distance at first order.
So the area swept from a surface S back to the tip is (2/3) a/theta, whatever S is. With
c = 3 f/R^2 the first variation per unit push is then
    r_k = a theta_k + c * swept area along l = (a/theta_l) (theta_l theta_k + 2 f/R^2),
and r_l is the same with k and l swapped. So r_k = 0, r_l = 0 and theta_l theta_k = -2f/R^2
are the same condition.

Part 1 tests that by shooting light rays from randomly dented spheres (l = 0 to 3, in space
and in time) through waves that contain every l and both parities, for Lambda > 0, = 0, < 0.
The background is conformally flat: g = C^2 (eta + eps h). Misses should fall like eps^2,
so by a factor of 4 when eps is halved. (The numerical error at eps = 0 is taken off.)
Part 2 compares the condition with Lemmas 1 and 2, by algebra.
Part 3 does the Dirichlet problem behind "First" in Appendix A(ii).
"""
import numpy as np
import sympy as sp
from numpy.linalg import det, inv

W = 1.3                                      # wave number
def wave(case):
    """conformal factor C(t,x,y,z), wave h_ab(t,x,y,z), Lambda, centre of the sphere"""
    if case == "dS":                         # flat slicing, H = 1, conformal time t < 0
        C = lambda X: -1/X[0]
        def h(X):                            # tensor mode, along z, both polarisations
            t, z = X[0], X[3]
            m = np.exp(-1j*W*t)*(1+1j*W*t)*np.exp(1j*W*z)
            H = np.zeros((4, 4)); H[1, 1] = m.real; H[2, 2] = -m.real
            H[1, 2] = H[2, 1] = .7*m.imag
            return H
        return C, h, 3., np.array([-1., 0, 0, 0])
    if case == "flat":
        def h(X):
            p = W*(X[3]-X[0])
            H = np.zeros((4, 4)); H[1, 1] = np.cos(p+.4); H[2, 2] = -H[1, 1]
            H[1, 2] = H[2, 1] = .7*np.sin(p); return H
        return (lambda X: 1.), h, 0., np.array([0., 0, 0, 0])
    C = lambda X: 1/X[3]                     # anti-de Sitter, Poincare patch, boundary at z = 0
    def h(X):                                # h_xy is a massless scalar on this space
        t, z = X[0], X[3]
        s = np.sin(W*z)-W*z*np.cos(W*z); c = np.cos(W*z)+W*z*np.sin(W*z)
        H = np.zeros((4, 4)); H[1, 2] = H[2, 1] = s*np.cos(W*t+.3)+.5*c*np.sin(W*t)
        return H
    return C, h, -3., np.array([0., 0, 0, 1.])

eta = np.diag([-1., 1, 1, 1])
class Space:
    def __init__(s, case, eps):
        s.C, s.h, s.Lam, s.o = wave(case); s.eps = eps
    def gh(s, X): return eta+s.eps*s.h(X)            # metric without the conformal factor
    def gam(s, X, v):                                 # -Gamma^a_bc v^b v^c
        d = 1e-3; dg = np.empty((4, 4, 4))
        for a in range(4):
            e = np.zeros(4); e[a] = d
            dg[a] = s.eps*(8*(s.h(X+e)-s.h(X-e))-(s.h(X+2*e)-s.h(X-2*e)))/(12*d)
        low = np.einsum('abc,a,b->c', dg, v, v)-.5*np.einsum('abc,b,c->a', dg, v, v)
        return -inv(s.gh(X))@low

rng = np.random.default_rng(3)
Aa, At = rng.normal(size=(2, 20))*.4
def ylm(n):
    x, y, z = n
    return np.array([.5, x, y, z, x*y, y*z, x*z, x*x-y*y, 3*z*z-1, x*y*z, x*(x*x-3*y*y),
                     y*(3*x*x-y*y), z*(x*x-y*y), z*(5*z*z-3)])
rho = .45
def surf(sp_, a, b, n0, e1, e2):                      # the dented sphere near direction n0
    n = n0+a*e1+b*e2; n = n/np.sqrt(n@n)
    X = sp_.o.copy(); X[1:] += rho*(1+sp_.eps*(Aa[:14]@ylm(n)))*n
    X[0] += rho*sp_.eps*(At[:14]@ylm(n)); return X
def frame(sp_, a, b, F):
    d = 1e-3; X = surf(sp_, a, b, *F)
    D = lambda i: (8*(surf(sp_, a+d*(i == 0), b+d*(i == 1), *F)-surf(sp_, a-d*(i == 0), b-d*(i == 1), *F))
                   -(surf(sp_, a+2*d*(i == 0), b+2*d*(i == 1), *F)-surf(sp_, a-2*d*(i == 0), b-2*d*(i == 1), *F)))/(12*d)
    T = [D(0), D(1)]; g = sp_.gh(X)
    ip = lambda u, v: u@g@v
    def perp(v, B):
        for u in B: v = v-ip(v, u)/ip(u, u)*u
        return v
    B = [T[0], perp(T[1], [T[0]])]
    t = perp(np.array([1., 0, 0, 0]), B); t /= np.sqrt(-ip(t, t))
    r = np.zeros(4); r[1:] = F[0]; r = perp(r, B+[t]); r /= np.sqrt(ip(r, r))
    return X, T, t, r
def shoot(sp_, a, b, F, sgn, L, N):
    """past-inward (sgn=-1: along -l, back to p) or future-inward (sgn=+1: along k, to q)"""
    X, T, t, r = frame(sp_, a, b, F); v = sgn*t-r
    dt = L/N; out = [X]
    f = lambda X, v: (v, sp_.gam(X, v))
    for _ in range(N):
        k1 = f(X, v); k2 = f(X+dt/2*k1[0], v+dt/2*k1[1]); k3 = f(X+dt/2*k2[0], v+dt/2*k2[1])
        k4 = f(X+dt*k3[0], v+dt*k3[1])
        X = X+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); v = v+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); out.append(X)
    return np.array(out)
def rays(sp_, F, sgn, N=48):
    """area element a(s) and swept area int a du, u the affine parameter of the true metric"""
    L = rho; d = 6e-3; P = {}
    for i, j in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (2, 0), (-2, 0), (0, 2), (0, -2)]:
        P[i, j] = shoot(sp_, i*d, j*d, F, sgn, L, N)
    u = lambda i, j: (8*(P[i, j]-P[-i, -j])-(P[2*i, 2*j]-P[-2*i, -2*j]))/(12*d)
    U, V = u(1, 0), u(0, 1); X = P[0, 0]; a = np.empty(N+1); C = np.array([sp_.C(x) for x in X])
    s = np.linspace(0, L, N+1)
    for m in range(N+1):
        g = sp_.gh(X[m]); q = np.array([[U[m]@g@U[m], U[m]@g@V[m]], [U[m]@g@V[m], V[m]@g@V[m]]])
        a[m] = C[m]**2*np.sqrt(abs(det(q)))
    w = np.ones(N+1); w[1:-1:2] = 4; w[2:-1:2] = 2
    swept = (w*a*C**2).sum()*L/N/3
    # d ln a/du at the surface, along the ray, from a polynomial fit
    c = np.polyfit(s[:9], np.log(a[:9]), 7)
    return a[0], c[-2]/C[0]**2, swept, C[0]

def test(case, eps, n):
    s = Space(case, eps); n = np.array(n, float); n /= np.sqrt(n@n)
    e1 = np.cross(n, [.3, .5, .8]); e1 /= np.sqrt(e1@e1); F = (n, e1, np.cross(n, e1))
    a, back, sweptl, C0 = rays(s, F, -1)
    _, thk, sweptk, _ = rays(s, F, +1)
    thl = -back                                       # back is along -l
    norm = 2/C0**2                                    # -(l.k) for true affine parameters
    R0 = AR[case]; f = 1-s.Lam*R0**2/3; c = 3*f/R0**2
    tt = thl*thk/norm                                 # theta_l theta_k with l.k = -1
    # push along k (unit): dA = a theta_k, V4 loses swept area times -(l.k)
    rk = a*thk+c*sweptl*norm; rl = a*thl-c*sweptk*norm
    x = tt+2*f/R0**2
    return x, rk*thl/a/norm, rl*thk/a/norm
AR = {}
def areal(case):                                      # areal radius of the round sphere
    C, _, _, o = wave(case); x, w = np.polynomial.legendre.leggauss(40)
    return np.sqrt(.5*sum(wi*(C(o+np.array([0, 0, 0, rho*xi])))**2*rho**2 for xi, wi in zip(x, w)))
print("Part 1. x = theta_l theta_k + 2f/R^2. Then r_k theta_l/a - x and r_l theta_k/a - x")
for case in ["dS", "flat", "AdS"]:
    AR[case] = areal(case)
    Lam = wave(case)[2]; print(f"{case}: Lambda R^2 = {Lam*AR[case]**2:.3f}, f = {1-Lam*AR[case]**2/3:.3f}")
    for n in [(1, .4, .2), (-.3, .8, -.6)]:
        base = np.array(test(case, 0, n)); print(f"   eps 0      size of each number {abs(base).max():.0e}")
        m = {}
        for eps in [2e-3, 1e-3]:
            x, k, l = np.array(test(case, eps, n))-base; m[eps] = (k-x, l-x)
            print(f"   eps {eps:.0e}  x {x: .4e}   misses {k-x: .2e} {l-x: .2e}")
        print("              ratio of misses", *(f"{a/b:.2f}" for a, b in zip(m[2e-3], m[1e-3])))

print("Part 2. Against the paper's lemmas, for every l")
R, La, r, mu, X, nu, ph, U = sp.symbols('R Lambda r mu X nu phi U')
f = 1-La*R**2/3
# cut u = R of p's cone: scalar curvature changes by nu/R^2, Gauss: R + tt = 2 La/3 - 2 C, -2 C = phi/R^3
dtt = ph/R**3-nu/R**2-2*mu*U/R**3
a_over_thl = R**2/(2/R)
print("   Lemma 1:", sp.simplify(a_over_thl*dtt-(-mu*U-(R**2*nu-R*ph)/(2*R))) == 0)
print("   Lemma 2:", sp.simplify(a_over_thl*(-2*mu*X/R**3)-(-mu*X)) == 0)
print("   round value and l = 0:", sp.simplify((2/R**2-2*f/R**2)-2*La/3) == 0,
      sp.simplify(sp.diff(-2*(1-La*r**2/3)/r**2, r).subs(r, R)-(-2*(-2)/R**3)) == 0)

print("Part 3. Conformal factor psi: d(3R) = -8 (Laplacian + Lambda) psi, on a cap of angle chi of the")
print("   3-sphere with Lambda = 3. Lowest Dirichlet eigenvalue of -Laplacian is (pi/chi)^2 - 1, against 3:")
for chi in [.5, 1., 1.4, 1.5, np.pi/2]:
    print(f"   chi {chi:.3f}  {(np.pi/chi)**2-1:.4f}")
