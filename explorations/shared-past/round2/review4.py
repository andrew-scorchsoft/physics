"""Referee checks for WHY-HORIZON.md (see REVIEW4.md). Own code: imports nothing from why_horizon.py.
Run: OPENBLAS_NUM_THREADS=1 python review4.py     G = c = hbar = 1, M = 1, Heaviside-Lorentz charge."""
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import solve_ivp
pi = np.pi; mp.mp.dps = 25
def head(t): print("\n== " + t)

head("1. Identity by a different proof: the kernel solves the separated equation, so its l-th part must be the decaying solution")
z, m, p, s = sp.symbols('z mu p s'); I = sp.I
def residual(sv, pv, sign):
    K = (1+m)**s*(z+1)**(-s)*(z-m)**(-s-1-I*p)*(z*z-1)**(I*p/2)*((z+1)/(z-1))**(sign*I*p/2)
    rad = (z*z-1)*sp.diff(K, z, 2)+2*(s+1)*z*sp.diff(K, z)+s*(s+1)*K
    ang = -sp.diff((1-m*m)*sp.diff(K, m), m)+2*s*s/(1+m)*K
    return [(e, abs(sp.N(((rad+(p*p+e*2*I*s*p*z)/(z*z-1)*K-ang)/K).subs({s: sv, p: pv, z: sp.Rational(17, 10), m: sp.Rational(3, 10)}), 20))) for e in (1, -1)]
for sv, pv in ((1, 0), (2, 0), (3, 0), (1, sp.Rational(3, 4)), (2, sp.Rational(3, 2))):
    print("  s=%s p=%s:" % (sv, pv), "smallest residual over sign conventions %.1e" % min(float(x[1]) for g in (1, 0, -1) for x in residual(sv, pv, g)))
print("  constant: l-th part of s!(1+mu)^s/((z+1)^s(z-mu)^(s+1)) over (-1)^s Q_l^(s) at z=1000 (should tend to 1):")
for l, sv in ((1, 1), (3, 1), (2, 2), (4, 2), (5, 4)):
    Z = mp.mpf(1000); d = lambda x: ((1+x)/2)**sv*mp.jacobi(l-sv, 0, 2*sv, x)
    J = mp.quad(lambda x: mp.factorial(sv)*(1+x)**sv/((Z+1)**sv*(Z-x)**(sv+1))*d(x), [-1, 0, 1])/2
    lead = mp.factorial(l)**2*2**l/mp.factorial(2*l+1)*mp.rf(l+1, sv)*Z**(-l-1-sv)
    print("   ", l, sv, mp.nstr(J/lead, 8))

# ---------------------------------------------------------------- finite-frequency modes, uncharged hole
def start(L, b, W, R):
    c = [1+0j]
    for n in range(1, 22): c.append((((n-1)*n-L)*c[n-1]-(2*(n-1)*(n-2)+2*(n-2)+b)*(c[n-2] if n > 1 else 0))/(2j*W*n))
    u = sum(k*R**-n for n, k in enumerate(c)); du = sum(-n*k*R**(-n-1) for n, k in enumerate(c))*(1-2/R)
    return u, du+1j*W*u        # phase e^{iWr*} dropped (irrelevant)
def modes(l, W, r0, sp_):
    """(X, dX/dr*) at r0 for unit-amplitude waves leaving the past horizon, and coming from infinity."""
    L = l*(l+1); b = 2*(1-sp_**2)
    def g(y, v):
        r = 2+np.exp(y); return [r*v[1], r*((1-2/r)*(L/r**2+b/r**3)-W*W)*v[0]]
    R = max(60, 3*L)/W; y0, y1, yh = np.log(R-2), np.log(r0-2), np.log(1e-9)
    o = start(L, b, W, R)
    A = solve_ivp(g, (y0, yh), o, t_eval=[y1, yh], rtol=1e-9, atol=0, method='DOP853').y
    up = A[:, 0]/((A[0, 1]+A[1, 1]/(1j*W))/2)
    B = solve_ivp(g, (yh, y0), [1+0j, -1j*W], t_eval=[y1, y0], rtol=1e-9, atol=0, method='DOP853').y
    inc = (o[0]*B[1, 1]-o[1]*B[0, 1])/(-2j*W)
    return up, B[:, 0]/inc
def tide(X, dX, r, W, L, M=1.):
    """|a|^2 averaged over the two helicities, a = r^-2 (d +- iW)(1/f)(d +- iW)(rX), d = d/dr*  (Regge-Wheeler X)."""
    f = 1-2*M/r; fr = 2*M/r**2; b = -6*M; ddX = (f*(L/r**2+b/r**3)-W*W)*X
    Y = r*X; dY = f*X+r*dX; ddY = f*fr*X+2*f*dX+r*ddX; out = 0
    for e in (1j*W, -1j*W):
        D = dY+e*Y; out += abs((ddY+e*dY)/f-D*fr/f+e*D/f)**2/r**4/2
    return out
def field(sp_, X, dX, r, W, l, M=1.):
    """angular weight x |field|^2 for one tangential component: E_x (s=1), E_+=(E_xx-E_yy)/2 (s=2). Canonical modes."""
    if sp_ == 1: return (2*l+1)/(8*pi)*(abs(dX)**2+W*W*abs(X)**2)/(r*r-2*M*r)
    return (2*l+1)/8*tide(X, dX, r, W, l*(l+1), M)/1.
W5 = lambda s_, w, a: (w**3+a*a*w)/(6*pi) if s_ == 1 else 2/5*w*(w*w+a*a)*(w*w+4*a*a)   # flat space, acceleration a; times coth

head("2. Absolute constant. First flat space: free waves summed with these weights against the textbook vacuum noise (w^3/6pi; 2G w^5/5 from the quadrupole formula)")
from scipy.special import spherical_jn as jn
for s_ in (1, 2):
    for r in (1., 5.):
        t = 0
        for l in range(s_, 40):
            X, dX = 2*r*jn(l, r), 2*(jn(l, r)+r*jn(l, r, True)); t += field(s_, X, dX, r, 1., l, 0.)/4
        print("  s=%d r=%g ratio %.10f" % (s_, r, t/W5(s_, 1., 0.)))
print("  Rindler static values: E_x: a^3/6pi^2;  E_+: (8/5pi) a^5, i.e. (4/5pi) G a^5 Q_ij Q_ij for Q = diag(q,-q,0)")

head("3. Schwarzschild, Unruh state, finite w then w->0. noise / static Rindler value, per unit PROPER time; nothing normalised at the horizon")
def noise(s_, r0, x):
    N = np.sqrt(1-2/r0); a = 1/(r0*r0*N); w = x*a; W = w*N; u = i = 0; ref = a**3/(6*pi**2) if s_ == 1 else 8/5/pi*a**5; first = None
    for l in range(s_, 60):
        U, V = modes(l, W, r0, s_); du = field(s_, *U, r0, W, l); u += du; i += field(s_, *V, r0, W, l)
        if du < 1e-9*u: break
    return N/(4*W)*u/np.tanh(4*pi*W)/ref, N/(4*W)*i/ref, l
for s_ in (1, 2):
    for r0 in (2.3, 4., 12.):
        print("  s=%d r=%-4g" % (s_, r0), "  ".join("w/a=%g: horizon %.6f infinity %.1e (l<=%d)" % ((x,)+noise(s_, r0, x)) for x in (.2, .05, .0125)))
print("  uniform acceleration at w/a=.2,.05: s=1", [round(float((1+x*x)*pi*x/np.tanh(pi*x)), 6) for x in (.2, .05)], " s=2", [round(float((1+x*x)*(1+x*x/4)*pi*x/np.tanh(pi*x)), 6) for x in (.2, .05)])
print("  far away, by energy absorption: Poisson's (16/45)M^6 Edot^2 with fluctuation-dissipation gives E_+ noise / (8/5pi)a^5 =", (16/45*18)/(4*pi)/(8/5/pi))

head("4. A single mass split 'along the sphere', far from the hole (Newtonian tide, dipole along the sphere balanced). Noise / uniform")
x = sp.symbols('x0:3'); R = sp.sqrt(sum(t*t for t in x)); q = sp.Rational(1, 2)
basis = [sp.diag(1, -1, 0)/sp.sqrt(2), sp.diag(1, 1, -2)/sp.sqrt(6)]+[sp.Matrix(3, 3, lambda i, j: int({i, j} == set(k)))/sp.sqrt(2) for k in ((0, 1), (0, 2), (1, 2))]
at = {x[0]: 0, x[1]: 0, x[2]: 1}; rows = []
for B in basis:
    ph = sum(B[i, j]*x[i]*x[j] for i in range(3) for j in range(3))/R**5
    H = sp.hessian(ph, x).subs(at); rows.append((H[0, 0], H[1, 1], H[2, 2], sp.diff(ph, x[2]).subs(at)))
var = lambda f: sp.simplify(sum(f(*t)**2 for t in rows))
plus = var(lambda a, b, c, d: (a-b)/2); lam = sp.Symbol('lam')
fam = sp.expand(sum((t[0]+lam*t[3])**2 for t in rows)/(sp.Rational(4, 3)*plus))   # isotropic: <E_xx^2> = (4/3)<E_+^2>
print("  coupling (m d^2/2)(E_xx + lam*dphi/dr / r): ratio =", sp.factor(fam))
for n, v in (("straight tangent line", 0), ("arc at fixed r", -1), ("equal support force in both branches", -sp.Rational(3, 2)), ("least possible", sp.solve(sp.diff(fam, lam))[0])): print("   %-40s lam=%-5s ratio %s = %.4f" % (n, v, fam.subs(lam, v), fam.subs(lam, v)))
print("  radial split, E_rr:", var(lambda a, b, c, d: c)/(sp.Rational(4, 3)*plus), "   bar turned from east to north, E_+: 1 (section 3)")

head("5. Charged hole, test light: static ODE modes, absolute, against (own pull)^3/6pi^2 and total pull")
for Q, r0 in ((.6, 4.), (.95, 2.3)):
    d = np.sqrt(1-Q*Q); rp = 1+d; kap = d/rp**2; D = r0*r0-2*r0+Q*Q; N = np.sqrt(D)/r0; tot = 0
    for l in range(1, 40):
        def g(y, v): e = np.exp(y); r = rp+e; return [v[1]*r*r/(e+2*d), l*(l+1)*v[0]*e/r**2]   # X, dX/dr*
        T = solve_ivp(g, (np.log(3000*r0), np.log(1e-10)), [1., -l/(3000*r0)], t_eval=[np.log(r0-rp), np.log(1e-10)], rtol=1e-11, atol=0, method='DOP853').y
        t = (2*l+1)*(T[1, 0]/T[1, 1])**2; tot += t
        if t < 1e-12*tot: break
    S = N*kap/(8*pi**2)*tot/D; print("  Q=%g r=%g: %.8f   against total pull %.7f" % (Q, r0, S/((d/(r0*r0*N))**3/(6*pi**2)), S/(((1-Q*Q/r0)/(r0*r0*N))**3/(6*pi**2))))

head("6. Kerr axis: static Teukolsky equation integrated directly; sum over l against p = 0, prediction 1+p^2/s^2")
def tk(s_, p_, z0):
    tot = 0
    for l in range(s_, 60):
        def g(y, v): e = np.exp(y); Z = 1+e; D = e*(e+2); return [e*v[1], e*(-2*(s_+1)*Z*v[1]-((p_*p_+2j*s_*p_*Z)/D-(l-s_)*(l+s_+1))*v[0])/D]
        T = solve_ivp(g, (np.log(1e4*z0), np.log(1e-8)), [1+0j, -(l+s_+1)/(1e4*z0)], t_eval=[np.log(z0-1), np.log(1e-8)], rtol=1e-10, atol=0, method='DOP853').y
        t = (2*l+1)*abs(T[0, 0]/T[0, 1]/1e-8**s_)**2; tot += t
        if t < 1e-11*tot: break
    return tot
for a in (.3, .8):
    d = np.sqrt(1-a*a)
    for s_ in (1, 2):
        pp = s_*a/d; print("  a=%g s=%d:" % (a, s_), *("z=%g %.6f" % (z0, tk(s_, pp, z0)/tk(s_, 0., z0)) for z0 in (1.4, 5.)), " predicted %.6f" % (1+pp**2/s_**2))
r, th, a, M = sp.symbols('r theta a M', positive=True)
Sg = r*r+a*a*sp.cos(th)**2; gtt = -(1-2*M*r/Sg); gtp = -2*M*a*r*sp.sin(th)**2/Sg
# spin of the star-fixed frame relative to gyroscopes on the axis = curl of (g_t phi/g_tt) x N^2/(2 N) per proper time
drag = sp.simplify(sp.limit(-gtp/sp.sin(th)**2, th, 0)/(r*r+a*a)); print("  turning of a star-fixed lab against its own gyroscopes on the axis, times N:", sp.factor(drag))
rp = M+sp.sqrt(M*M-a*a); print("   at the horizon, minus Omega_H =", sp.simplify(drag.subs(r, rp)-a/(2*M*rp)))
for rr in (1.6001, 1.7, 2., 4., 20.):
    A, d = .8, .6; dr = 2*A*rr/(rr*rr+A*A)**2; OH = A/(2*1.6); p1 = (OH-dr)/(d/(2*1.6)); P = A/d; F = lambda t: (1+t*t)*(pi*t/np.tanh(pi*t) if t else 1)
    print("   a=0.8 r=%-7g star-fixed factor %.3f; turning still left for a gyroscope-fixed lab, p=%.4f" % (rr, F(P), p1))

head("7. Two holes and a strut (half-lengths 1 and .5, centres 5 apart)")
R2, m1, m2 = 25., 1., .5; k = (R2-(m1-m2)**2)/(R2-(m1+m2)**2)
print("  if the outside axis is smooth, the segment between is conical and the pull there is %.4f times larger: ratio at Z=0 is %.3f, not 31" % (k, 31/k))
