"""Referee's own checks of section 4 of REFEREE-SOUND.md, and of a version at one finite scale.  c = hbar = 1.  h = 1 - g.
Leading form L(w,k), Re L >= 0 in the forward tube.  General isotropic one (derived in REPORT.md):
   L = -i w [T1 + sum_j m_j (w^2-k^2)/((1-x_j^2)(w^2-x_j^2 k^2)) ],   T1, m_j >= 0, 0 <= x_j < 1
T(v) = L(i, iv); drag d(x) = -Im L(x+i0,1); weakening of Newton's pull at rest: ell0 = Re L(0+i0, 1)."""
import numpy as np
from scipy.integrate import quad
rng = np.random.default_rng(1); pi = np.pi
def rnd(p): # random point of the tube
    b = rng.normal(size=3); b *= rng.random()/np.linalg.norm(b); s = np.exp(rng.normal())
    return rng.normal()*2+1j*s, rng.normal(size=3)*2+1j*s*b
print("1. Each extreme form -iw(w^2-k.k)/(w^2-x^2 k.k) has Re >= 0 in the full 3+1 tube, and T(v) = (1-v^2)/(1-x^2 v^2)")
lo = 9
for _ in range(200000):
    w, k = rnd(0); kk = (k*k).sum(); x = rng.random(); L = -1j*w*(w*w-kk)/(w*w-x*x*kk); lo = min(lo, L.real/abs(L))
print(f"   least Re L/|L| over 2e5 random points: {lo:.1e} (must be >= 0)")
def Zc(c):  # sqrt(k^2 - w^2/c^2), Re >= 0
    return lambda w, k: -1j*np.sqrt((w/c)**2-k*k+0j)*np.where((np.sqrt((w/c)**2-k*k+0j)).imag >= 0, 1, -1)
def law(xs, ms, T1, cs=(), As=()):  # smooth mix: smear every x_j into a box so that d is a function
    return lambda w, k: -1j*w*T1+sum(A*Zc(c)(w, k) for c, A in zip(cs, As))+sum(m*boxed(w, k, x) for x, m in zip(xs, ms))
gx, gw = np.polynomial.legendre.leggauss(40)
def boxed(w, k, x, wid=.08):
    y = x+wid*gx; bump = (1-gx**2)**3; bump = bump*gw/(bump*gw).sum()
    return sum(b*(-1j*w)*(w*w-k*k)/((w*w-yy*yy*k*k)) for yy, b in zip(y, bump))
print("2. Formula (b), against exact L.  Drag taken from L just above the real axis (eps = 1e-3 for the smeared laws)")
def Tformula(L, v, eps, pts=()):
    d = lambda th: -L(np.sin(th)+1j*eps*0+1j*eps, 1.).imag
    f = lambda th: np.sin(th)*d(th)/(1-(v*np.sin(th))**2)
    I = quad(f, 0, pi/2, points=[np.arcsin(p) for p in pts] or None, limit=2000, epsabs=1e-10)[0]
    T0 = (L(1j, 0j)).real
    return np.sqrt(1-v*v)*(T0+2/pi*v*v*I)
for name, L, eps, pts in (("pure delay", law((), (), 1.), 1e-12, ()), ("sound cone 0.3", law((), (), 0, (.3,), (1.,)), 1e-12, (.3,)),
        ("sound cone 0.95 + light cone + delay", law((), (), .2, (.95, 1.), (1., 2.)), 1e-12, (.95,)),
        ("sqrt(w k)-like: harmonic mean of w and Z(1)", lambda w, k: 1/(1/(-1j*w)+1/Zc(1.)(w, k)), 1e-12, ())):
    print(f"   {name:46s}", "  ".join(f"v={v}: {Tformula(L, v, eps, pts):.6f} / {L(1j, 1j*v).real:.6f}" for v in (.3, .8, .99)))
# drag that is a distribution: one atom at x0, the pole is moved off the axis by integrating along an arc in the upper half plane
print("   an atom (drag ~ principal value 1/(x0^2-x^2), a distribution): use a contour above the cut")
x0 = .6; La = lambda w, k: -1j*w*(w*w-k*k)/(w*w-x0*x0*k*k)
for v in (.3, .8, .99):
    # Q(rho) = L(rho,1)/sqrt(1-rho^2);  Q(1/v) = T0 + (1/2 pi i) oint Q(z)/(z-1/v) (-dz) round the cut on an ellipse
    n = 40000; t = 2*pi*(np.arange(n)+.5)/n; r = .5*(1/v-1)/1.; e = np.arccosh(1+r); z = np.cosh(e+1j*t); dz = np.sinh(e+1j*t)*1j*2*pi/n
    S = lambda z: -1j*np.sqrt(z-1)*np.sqrt(z+1); Q = La(z, 1.)/S(z)
    val = (1-(Q-1)/(z-1/v)*dz/(2j*pi)).sum()-(n-1) if False else 1-((Q-1)/(z-1/v)*dz).sum()/(2j*pi)
    print(f"      v={v}: {np.sqrt(1-v*v)*val.real:.6f} / {La(1j, 1j*v).real:.6f}")
print("3. NEW, exact at one scale M, no leading form:  h(iM g, iM g v) = h(0,M) + (1/pi) int_0^inf dth Im g(M sinh th, M cosh th) [2coth th - tanh(th-a) - tanh(th+a)],  v = tanh a, g = cosh a")
Zb = lambda c, w, k: (lambda r: -1j*r*np.where(r.imag >= 0, 1, -1))(np.sqrt((w/c)**2-k*k+0j))
laws = {"[(1+Z(.4))(1+Z(1))]^-8": lambda w, k: ((1+Zb(.4, w, k))*(1+Zb(1., w, k)))**-8,
        "clock (1-iw)^-1 x (1+Z(1))^-1": lambda w, k: 1/((1-1j*w)*(1+Zb(1., w, k))),
        "section 3's flat clock, overshoots": lambda w, k: (1+5j*w*-1)/(1-1j*w)**5 if True else 0}
for name, g in laws.items():
    for M, a in ((.3, 0.), (1., 1.5), (5., 3.)):
        D = lambda th: g(M*np.sinh(th)+1e-13j, M*np.cosh(th)).imag; K = lambda th: 2/np.tanh(th)-np.tanh(th-a)-np.tanh(th+a)
        I = sum(quad(lambda th: D(th)*K(th), lo, hi, limit=800, epsabs=1e-11)[0] for lo, hi in ((1e-9, np.arctanh(.4)), (np.arctanh(.4), a+1), (a+1, a+8), (a+8, a+22)))
        l = 1-g(1j*M*np.cosh(a), 1j*M*np.sinh(a)); r = 1-g(1e-13j, M+0j)+I/pi
        print(f"   {name:36s} M={M:3.1f} a={a}: {l.real:.6f} / {r.real:.6f}")
print("4. NEW.  Drag-free below c: T(v) <= ell0 sqrt(1/c^2 - v^2), equality only for the sound cone.  Random extreme laws (REPORT.md):")
worst = 0
for _ in range(200000):
    c = rng.uniform(.05, .999); n = rng.integers(1, 5); y = rng.uniform(c, 1, n); m = rng.exponential(size=n); A = (m*y*y/(1-y*y)).sum()+rng.exponential()*rng.integers(0, 2)
    v = rng.random()**.3; T = np.sqrt(1/c**2-v*v)*(A-(m*v*v*y*y/(1-y*y*v*v)).sum()); worst = max(worst, T/((A+m.sum())*np.sqrt(1/c**2-v*v)))
print(f"   largest T(v)/bound: {worst:.6f} (must be <= 1)")
