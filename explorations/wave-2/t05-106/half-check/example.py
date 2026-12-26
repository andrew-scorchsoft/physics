"""Attacks on the referee's example, without its code. Run: python example.py   (about 20 seconds)"""
import numpy as np, sympy as sp
from scipy.linalg import expm
ok = True
def rep(n, c, x=""):
    global ok; ok &= bool(c); print("PASS " if c else "FAIL ", n, x)

# 1. F_{mu nu} = f^{ij} B_i B_j G(v) is traceless and conserved for ANY function G and constant traceless f (one boundary
#    point is enough, by adding up). Chart: tau = -eta > 0, ds^2 = (-dtau^2+dx^2)/tau^2.
t = sp.symbols('tau', positive=True); x = sp.symbols('x1:4', real=True); y = (t,)+x; G = sp.Function('G')
r2 = sum(a*a for a in x); v = (t*t-r2)/(2*t)
# embedding X = (time, last, space) for the expanding half; null vector xi(x') and its derivative at x' = 0
X = sp.Matrix([(1-t*t+r2)/(2*t), (1+t*t-r2)/(2*t), *[a/t for a in x]]); eta5 = sp.diag(-1, 1, 1, 1, 1)
assert sp.simplify((X.T*eta5*X)[0]-1) == 0
xi = sp.Matrix([1, 1, 0, 0, 0])*sp.Rational(1, 2)       # X.xi = (tau^2-r^2)/(2 tau) up to sign, fixed on the next line
sg = sp.simplify((X.T*eta5*xi)[0]/v); xi = xi/sg if sg.is_number else None
Z = [sp.Matrix([0, 0, *[1 if j == i else 0 for j in range(3)]]) for i in range(3)]
dot = lambda a, b: (a.T*eta5*b)[0]
if xi is None:                                            # the other null vector is the boundary point x' = 0
    xi = sp.Matrix([1, -1, 0, 0, 0])*sp.Rational(1, 2); sg = sp.simplify(dot(X, xi)/v)
    assert sg.is_number, sg; xi = xi/sg
E = [X.diff(c) for c in y]
B = [[sp.simplify(dot(E[m], Z[i])*v-dot(E[m], xi)*dot(X, Z[i])) for m in range(4)] for i in range(3)]
g = sp.diag(-1, 1, 1, 1)/t**2; gi = g.inv()
Gam = [[[sum(gi[a, d]*(g[d, b].diff(y[c])+g[d, c].diff(y[b])-g[b, c].diff(y[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
bad = []
for f in (sp.diag(1, -1, 0), sp.diag(1, 1, -2), sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])):
    F = sp.Matrix(4, 4, lambda m, n: sum(f[i, j]*B[i][m]*B[j][n] for i in range(3) for j in range(3))*G(v))
    bad.append(sp.simplify(sum(gi[m, m]*F[m, m] for m in range(4))))
    for n in range(4):
        d = sum(gi[m, m]*(F[m, n].diff(y[m])-sum(Gam[a][m][m]*F[a, n]+Gam[a][m][n]*F[m, a] for a in range(4))) for m in range(4))
        bad.append(sp.simplify(d.doit()))
rep("1. F is traceless and conserved for any profile G, all components", all(b == 0 for b in bad))

# 2. The kernels are positive BY CONSTRUCTION: W_nu(b,b) = int over the boundary of |traceless part of beta_ij|^2, with
#    beta_ij = int b^{mu nu} B_i B_j (v -+ i0)^{-7/2-i nu}. Test their invariance under finite group elements, including ones
#    that move the half, with points pushed into the complex tube so that the integral converges absolutely.
def kernel(XA, A, YB, C, nu, n=(48, 36, 48)):
    a, wa = np.polynomial.legendre.leggauss(n[0]); c, wc = np.polynomial.legendre.leggauss(n[1]); p = 2*np.pi*np.arange(n[2])/n[2]
    chi = np.pi*(a+1)/2; CH, CT, PH = np.meshgrid(chi, c, p, indexing='ij'); st = np.sqrt(1-CT**2); s = np.sin(CH)
    m = np.stack([np.cos(CH), s*CT, s*st*np.cos(PH), s*st*np.sin(PH)], -1)
    w = wa[:, None, None]*np.pi/2*wc[None, :, None]*s**2*2*np.pi/n[2]
    def beta(P, U):
        vv = -P[0]+m@P[1:]; ux = -U[0]+m@U[1:]
        b = U[1:]*vv[..., None]-ux[..., None]*P[1:]; return vv, b-(b*m).sum(-1)[..., None]*m
    v1, b1 = beta(XA, A); v2, b2 = beta(YB, C)
    S = (b1*b2).sum(-1)**2-(b1*b1).sum(-1)*(b2*b2).sum(-1)/3
    return np.sum(w*S*np.exp((-3.5-1j*nu)*np.log(v1)+(-3.5+1j*nu)*np.log(v2)))
rng = np.random.default_rng(3); e5 = np.diag([-1., 1, 1, 1, 1])
def point(tm, n, eps):
    n = np.array(n)/np.linalg.norm(n); z = tm-1j*eps; P = np.r_[np.sinh(z), np.cosh(z)*n]
    A = rng.normal(size=5)+0j; return P, A-(A@e5@P)*P
P1, A1 = point(.3, [1, .2, -.4, .1], .7); P2, A2 = point(-.5, [.6, -.3, .5, .2], -.7); err = []
for nu in (0., 1.3, 4.):
    w0 = kernel(P1, A1, P2, A2, nu)
    for size in (.3, .7):
        M = rng.normal(size=(5, 5)); L = expm(size*(M-M.T)@e5/2)
        err.append(abs(kernel(L@P1, L@A1, L@P2, L@A2, nu)/w0-1))
rep("2. massive spin-2 kernels, all helicities at once, unchanged by finite boosts and rotations", max(err) < 1e-6, "largest error %.0e" % max(err))
w0, w1 = [kernel(*P, 1.3) for P in ((P1, A1, P2, A2), (P1, A1, L@P2, L@A2))]
rep("   planted failure: moving only one of the two points is noticed", abs(w1/w0-1) > 1e-2)

# 3. The referee's functional, transformed in conformal time. On v = const, tau = v(1+cosh th), z = v sinh th, d tau dz = tau dv dth:
#    Phi(w) = 2 pi int dv v^2 M(v) int dth tau^2 e^{i w tau-ikz}. For |w| < k shift th by -i pi/2: factor e^{-v sqrt(k^2-w^2)}.
a, b = .3, 1.5
bump = lambda v: np.exp(-1/np.clip(1-((2*v-a-b)/(b-a))**2, 1e-12, None))
gx, gw = np.polynomial.legendre.leggauss(400)
def Phi(w, k):
    V = (a+b)/2+(b-a)/2*gx; u = np.linspace(-6, 6, 1201); kap = np.sqrt(k*k-w*w); th0 = np.arctanh(w/k)
    U = u[None, :]; c = 1+np.cosh(U+th0-.5j*np.pi)
    I = np.sum(V[:, None]**2*c**2*np.exp(-V[:, None]*kap*np.cosh(U)), 1)*(u[1]-u[0])*np.exp(1j*w*V)
    return 2*np.pi*np.sum(gw*(b-a)/2*V**2*bump(V)*I)
# check of the transform: phi(tau) = 2 pi tau int dz e^{-ikz} v^2 M(v), windowed
def phi(tau, k):
    zz = tau*GX; vv = (tau*tau-zz*zz)/(2*tau); m = np.where((vv > a) & (vv < b), bump(np.clip(vv, a+1e-9, b-1e-9)), 0)
    return 2*np.pi*tau*np.sum(GW*tau*np.cos(k*zz)*vv**2*m)
GX, GW = np.polynomial.legendre.leggauss(3000); L = 14.; k, w = 2.5, .4
ta = np.linspace(.01, 5.5*L, 6001); D = np.array([phi(s, k) for s in ta])
num = np.sum(D*np.exp(1j*w*ta)*np.exp(-(ta/L)**4))*(ta[1]-ta[0]); ex = Phi(w, k)
rep("3. transform of the referee's functional, two ways", abs(num/ex-1) < .02, f"{num:.4f} {ex:.4f}")
print("   its response to steady sources (w=0), device made at tau0 = 2a:   k tau0, |Phi(0)|/|Phi(0)| at k tau0 = 6, exp(-k tau0/2)")
ks = np.array([10., 40., 80., 160., 320.]); R = np.array([abs(Phi(0., kk)) for kk in ks]); R /= R[0]
for kk, rr in zip(ks, R): print(f"     {kk*2*a:6.0f}   {rr:.1e}   {np.exp(-(kk-ks[0])*a):.1e}")
rep("   steady sources are suppressed at least as fast as exp(-k tau0/2)", all(R <= 1.0001*np.exp(-(ks-ks[0])*a)))

# 4. Joint state of matter and a one-number record: positive exactly when s^2 >= c/4.
Q = rng.normal(size=(12, 30)); g0 = rng.normal(size=30); g0 /= np.linalg.norm(g0); gJ = Q@g0; D = ((Q[:, None]-Q[None])**2).sum(-1); low = {}
for s2 in (.25, .2):
    low[s2] = min(np.linalg.eigvalsh(np.exp(-D/2+(gJ[:, None]-gJ[None])**2/(8*s2)-(r-gJ[:, None])**2/(4*s2)-(r-gJ[None])**2/(4*s2)))[0] for r in np.linspace(-3, 3, 13))
Q1 = np.outer(np.linspace(-2, 2, 12), g0); gJ = Q1@g0; D = (gJ[:, None]-gJ[None])**2
bad = np.linalg.eigvalsh(np.exp(-D/2+D/(8*.2)))[0]
rep("4. joint state positive at s^2 = c/4, not positive below it", low[.25] > -1e-10 and bad < -1e-3, f"{low[.25]:.0e} {bad:.2f}")
raise SystemExit(not ok)
