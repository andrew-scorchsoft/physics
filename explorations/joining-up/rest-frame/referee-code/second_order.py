"""Referee's check of the two-kick argument (boosts/PROOF.md, section 2) and of a repair for its stated gap.
Pair of scalars of mass m, linear gravity with response parts f2 (spin 2) and f0 (spin 0), Einstein = (1,1),
Newton's law fixes (2/3) f2 - (1/6) f0 = 1/2.  About 20 s."""
import numpy as np
eta = np.diag([-1., 1, 1, 1]); dot = lambda a, b: -a[0]*b[0]+a[1:]@b[1:]
m = 1.
# A. trace-only amplitude: check X = 4m^4(1/d1+1/d2) - 2m^2 by brute-force second-order perturbation of the mode equation
#    chi'' = -(q^2 + m^2 (1+phi)^2) chi with phi = a cos(k1.x - w1 t) + b cos(k2.x - w2 t), P = (2w, 0), read off chi_q -> chi*_{-q}
w = 1.3; q = np.sqrt(w*w-m*m); c = .35; k = 1.301; w1 = w2 = w      # spacelike kicks +-k along z
qv = np.array([q*np.sqrt(1-c*c), 0, q*c]); kz = np.array([0, 0, k])
# Bogoliubov amplitude per time at order a b, closed form: X a b/(8 w) with phi = a cos + b cos (each gives half)
E = lambda v: np.sqrt(v@v+m*m)
eps = 3e-3; T = 400.; dt = .01
def run(a, b):
    # modes q, q-k, q+k (one kick each): complex amplitudes u of chi_n(t); start: chi_{q} mode function exp(-i w t)
    n = np.array([-2, -1, 0, 1, 2]); om2 = np.array([(qv+j*kz)@(qv+j*kz)+m*m for j in n]); u = np.zeros(5, complex); v = u.copy(); u[2] = 1; v[2] = -1j*w
    # phi(x,t) = sum_j phi_j e^{i j k z}: a cos(kz-wt) + b cos(-kz-wt)
    def acc(u, t):
        p1 = (a*np.exp(-1j*w1*t)+b*np.exp(1j*w2*t))/2; pm = np.conj(p1)     # coefficient of e^{+ikz}, e^{-ikz}
        r = -om2*u-0j; f = np.zeros(5, complex)
        f[1:] += p1*u[:-1]; f[:-1] += pm*u[1:]
        g = np.zeros(5, complex); g[1:] += p1*f[:-1]; g[:-1] += pm*f[1:]
        return r-m*m*(2*f+g)
    t = 0.; A = acc(u, t); out = []
    for i in range(int(T/dt)):
        v += dt/2*A; u += dt*v; t += dt; A = acc(u, t); v += dt/2*A
        if i % 50 == 0: out.append((t, (u[2]+v[2]/(1j*w))/2*np.exp(-1j*w*t)))     # part of e^{+iwt}
    o = np.array(out); s = np.exp(0*o[:, 0]); return np.polyfit(o[:, 0].real, o[:, 1], 1)[0]
beta = (run(eps, eps)-run(eps, -eps))/2/eps**2
p1, p2 = np.array([w, 0, 0, k]), np.array([w, 0, 0, -k]); q1 = np.r_[w, qv]
d = lambda p: m*m+dot(q1-p, q1-p); X = 4*m**4*(1/d(p1)+1/d(p2))-2*m*m
print("A. growth of the pair amplitude per a b: %.4f, from X/(8w): %.4f" % (abs(beta), abs(X)/(8*w)))
# B. mixture of spin 2 and spin 0.  Minimal scalar: single-kick vertex T_mn = q_m k_n + k_m q_n - eta_mn (q.k + m^2) (all outgoing/incoming signs below),
#    plus contact terms that depend on conventions and only feed pair spins J <= 2.  Take spins J >= 4 only.
x, wx = np.polynomial.legendre.leggauss(400); ph = 2*np.pi*np.arange(16)/16
from numpy.polynomial import legendre as Lg
from scipy.special import lpmv
def comps(w, c):
    """transverse vertex products for near-light-like head-on kicks: v = (TT+, TTx, S) of 2 q_i q_j, times 1/d1+1/d2"""
    q2 = w*w-m*m; s2 = 1-c*c; pr = 1/(w*w-q2*c*c); t = q2*s2/np.sqrt(2)*2
    return t, pr
def Jge4(f, M):
    """remove spherical harmonics J = |M|..3 from f(c) e^{iM phi}"""
    r = f.copy()
    for J in range(abs(M), 4):
        P = lpmv(abs(M), J, x); r = r-P*np.sum(wx*r*P)/np.sum(wx*P*P)
    return r
for w in (1.2, 2., 5.):
    t, pr = comps(w, x); base = t*t*pr
    # helicity content: TT(+-2 each side) x TT, TT x S, S x S -> phi dependence M = 0/4, 2, 0
    n = lambda M: np.sum(wx*Jge4(base, M)**2)
    # TT x TT has |M| = 4 and 0 in equal parts.  Each unit-normalised: v_TT = t(cos2phi, sin2phi), v_S = t
    A = (n(4)+n(0))/2; B = n(2); C = n(0)
    f2 = np.linspace(-20, 20, 40001); val = f2**2*A+2*f2*(1-f2)*B+(1-f2)**2*C
    print(f"B. w={w}: J>=4 part of Tr(F1 X F2 X+) over all spin mixes with Newton fixed: least {val.min():.3e} at f2={f2[val.argmin()]:.2f}; Einstein {A:.3e}, trace only {C:.3e}; B^2/AC={B*B/A/C:.3f}")
# C. double pole at d1 = 0: T.F.T for an on-shell mass, any spin mix, equals Newton's combination
r = np.random.default_rng(1)
for _ in range(3):
    f2 = r.uniform(-5, 5); f0 = 4*f2-3; Q = r.uniform(1e-3, .5); p = np.array([0, 0, 0, Q])
    a = np.r_[0, r.normal(size=2), 0]+0j; a[0] = np.sqrt(a[1:]@a[1:]+m*m+Q*Q/4)        # R with R.p = 0, R^2 = -(m^2+Q^2/4)
    R = a.real; th = eta-np.outer(eta@p, eta@p)/Q**2
    TT = 2*np.outer(R, R); Tl = eta@TT@eta; tr = np.trace(eta@TT)
    val = f2*(np.sum(TT*Tl)-tr**2/3)-f0/6*tr**2
    print("C. T.F.T/(4 m^4) = %.6f; Newton 1/2 x (1+Q^2/4m^2)^2 = %.6f" % (val/4/m**4, .5*(1+Q*Q/4/m**2)**2))
# D. size: trace-only Newton pull, 1/mu_hi = 52 um up to 1 m, pairs with total momentum up to K
MP = 1.22089e28; hbc = 1.97327e-7; t0 = 13.8e9*3.156e7/6.58212e-16; cap = 1e-17*6.2415e18/1e6*(hbc*100)**3
def Eint(m, K):
    L2 = (2*np.log(1/52e-6))**2; M = np.geomspace(2.0001, 60, 400); lam = []
    for y in M:
        w = y/2; q2 = w*w-1; X = 4/(w*w-q2*x*x)-2; lam.append(.5*np.pi/2*(4*np.pi)**2*L2*.5*np.sum(wx*X*X)/2*np.sqrt(q2)/w/(8*np.pi))
    lam = np.array(lam)                                    # times (m/MP)^4 = rate per d^4P/(2 pi)^4
    kk = np.geomspace(1e-2*m, max(K, 1.0001e-2*m), 400)    # energy rate = int 4 pi k^2 dk ds/2 lam
    s = (M*m)**2
    # keep pairs with total energy < K
    f = np.array([np.trapezoid(np.where(k*k+s < K*K, lam/2, 0), s) for k in kk])
    return (m/MP)**4*np.trapezoid(4*np.pi*kk**2*f, kk)/(2*np.pi)**4*t0
for nme, mm in (("electron", 5.11e5), ("point-like pion", 1.35e8)):
    Ks = np.geomspace(2.01*mm, 1e5*mm, 400); e = np.array([Eint(mm, K) for K in Ks]); i = np.argmax(e > cap)
    print(f"D. {nme}: light budget 1e-17 J/m^3 passed when pairs up to {Ks[i]:.1e} eV are allowed; kick boost there about {Ks[i]/2/(hbc/52e-6):.0e} (52 um) to {Ks[i]/2/hbc:.0e} (1 m)")
