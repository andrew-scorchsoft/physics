"""Checks for K01: the blur (decoherence exponent) from Gaussian graviton noise.
Run: python check_k01.py   (about 10 s; needs numpy, scipy, mpmath)
Units hbar = c = G = 1 unless stated. Every line prints: name, ours, target, ok."""
import numpy as np, mpmath as mp
from scipy.integrate import quad
bad = 0
def show(name, a, b, tol=1e-6):
    global bad
    ok = abs(a - b) <= tol * max(1, abs(b)); bad += not ok
    print(f"{name:66s} {float(a):.8g}  {float(b):.8g}  {'ok' if ok else 'FAIL'}")

print("1. Same total blur in two frames, moving thermal bath, relativistic conserved source")
eta = np.diag([1., -1, -1, -1])
def dot(a, b): return a @ eta @ b
def boost(v):
    v = np.array(v, float); v2 = v @ v; g = 1/np.sqrt(1 - v2); L = np.eye(4)
    L[0, 0] = g; L[0, 1:] = L[1:, 0] = -g*v; L[1:, 1:] += (g - 1)*np.outer(v, v)/v2
    return L
def mom(m, p): p = np.array(p, float); return np.array([np.sqrt(m*m + p@p), *p])
# difference source: branch 1 = momenta p1,p2; branch 2 = q1,q2; same total momentum
p1, p2 = mom(1, [.6, .2, 0]), mom(2, [-.6, -.2, 0])
E = p1[0] + p2[0]; f = lambda s: mom(1, [0, s, 0])[0] + mom(2, [0, -s, 0])[0] - E
from scipy.optimize import brentq
s = brentq(f, 0, 3); legs = [(1, p1), (1, p2), (-1, mom(1, [0, s, 0])), (-1, mom(2, [0, -s, 0]))]
P = p1 + p2; u = boost([.3, -.2, .5]) @ np.array([1., 0, 0, 0]); Temp = .2
x, wx = np.polynomial.legendre.leggauss(24); r, wr = np.polynomial.legendre.leggauss(60)
ph = 2*np.pi*np.arange(48)/48
def gamma(L, tt):
    Pk, uk, lg = L@P, L@u, [(e, L@p) for e, p in legs]; tot = 0
    for c, wc in zip(x, wx):
        for a in ph:
            si = np.sqrt(1 - c*c); n = np.array([1, si*np.cos(a), si*np.sin(a), c])
            w = 6*(r + 1)/dot(Pk, n); dw = 6*wr/dot(Pk, n)           # integrate over k.P in 0..12
            T0 = sum(e*np.outer(p, p)/dot(p, n) for e, p in lg)      # T(k) = T0/w * exp(-(k.P)^2/8)
            if tt:                                                   # TT projector, spatial parts only
                N = n[1:]; Pj = np.eye(3) - np.outer(N, N); A = Pj@T0[1:, 1:]@Pj
                c2 = np.sum(A*A) - .5*np.trace(A)**2
            else:                                                    # covariant form
                c2 = np.sum((eta@T0@eta)*T0) - .5*np.trace(eta@T0)**2
            occ = 1/np.expm1(w*dot(uk, n)/Temp)
            tot += wc*(2*np.pi/48)*np.sum(dw*w*c2/w**2*(1 + 2*occ)*np.exp(-(w*dot(Pk, n))**2/4)*(w*dot(Pk, n))**2)
    return tot*2*np.pi/(2*np.pi)**3
g0 = gamma(np.eye(4), True)
show("TT projector vs covariant contraction", g0, gamma(np.eye(4), False), 1e-9)
show("frame boosted by (0.4,0.3,-0.2)", gamma(boost([.4, .3, -.2]), True), g0, 1e-6)

print("2. Slow body in a hot bath moving at V: rate relative to a bath at rest")
def F(V, along):
    g = 1/np.sqrt(1 - V*V)
    if along: wgt = lambda c: (1 - c*c)**2                            # stretched along V
    else: wgt = lambda c: 1 - (1 - c*c) + 3*(1 - c*c)**2/8            # phi average of (1-n_x^2)^2
    return quad(lambda c: wgt(c)/(g*(1 - V*c)), -1, 1)[0]/quad(wgt, -1, 1)[0]
show("along V, small-V coefficient (-5/14)", (F(.01, 1) - 1)/1e-4, -5/14, 1e-3)
show("across V, small-V coefficient (-1/14)", (F(.01, 0) - 1)/1e-4, -1/14, 1e-3)
V = .6; h = np.arctanh(V); az = 2*np.pi*np.arange(16)/16
def tilt(cb):                                                       # stretched at angle b to V
    w = lambda c: np.mean((1 - (c*cb + np.sqrt((1 - c*c)*(1 - cb*cb))*np.cos(az))**2)**2)
    return quad(lambda c: w(c)/(1.25*(1 - V*c)), -1, 1)[0]/quad(w, -1, 1)[0]
cb, wb = np.polynomial.legendre.leggauss(8)
show("average over directions vs eta/sinh(eta) (2611.04512), V=0.6", sum(b*tilt(a) for a, b in zip(cb, wb))/2, h/np.sinh(h), 1e-8)

print("3. Published numbers of 2607.20867, Gaussian path (m = d = tau = 1)")
Q2 = lambda w: 2*np.pi/3*np.exp(-w*w/2)
show("vacuum, 8/15", quad(lambda w: w**5*Q2(w), 0, 40)[0]/(10*np.pi), 8/15)
show("inflation, pi/20 (H0 = Omega = 1)", 3/40*quad(lambda w: w*Q2(w), 0, 40)[0], np.pi/20)
gt = 1/(5*np.pi)*quad(lambda w: w**4*Q2(w), 0, 40)[0]               # hot bath, 2n = 2T/w, T=1
qdd = lambda t: (4*t*t - 2)*np.exp(-t*t)
show("hot bath: frequency form = (T/5) int (d2Q/dt2)^2", gt, (2/3)/5*quad(lambda t: qdd(t)**2, -9, 9)[0])

print("4. Flat gravitational-wave background: I = int_0^inf w |Q(w)|^2 dw")
ga = lambda t: np.exp(-t*t)
N = 1201; t = np.linspace(-9, 9, N); d = t[1] - t[0]; D = t[:, None] - t[None]
with np.errstate(all='ignore'): K = (ga(t)[:, None] - ga(t)[None])**2/D**2
K[np.diag_indices(N)] = (2*t*np.exp(-t*t))**2
tail = 2*2*quad(lambda a: ga(a)**2*(1/(9 - a) + 1/(9 + a))/2, -8, 8)[0]   # one time outside the box
show("time-domain form, Gaussian (target pi)", .5*(K.sum()*d*d + tail), np.pi, 2e-3)
mp.mp.dps = 20
tri = mp.quad(lambda y: (1 - mp.sin(y)/y)**2/y**3, [mp.mpf('1e-3'), 1, 5, 10, 20, 40, 80, 160]) + 1/mp.mpf(2)/160**2
print(f"   straight out and back at speed v for time T: I = {float(tri):.5f} V^2 T^4 (sharp cut gives 1)")
n = 2**20; L = 400.; tt = np.arange(n)*L/n; q = np.minimum(tt, 1 - tt).clip(0)**2; w = 2*np.pi*np.arange(n//2 + 1)/L
show("same number by FFT", np.trapezoid(w*np.abs(np.fft.rfft(q)*L/n)**2, w), float(tri), 1e-4)
def hold(T):                                                        # tanh ramps of width 1, held for T
    n = 2**18; L = 40*T + 400; tt = np.arange(n)*L/n - L/2
    q = .5*(np.tanh(tt + T/2) - np.tanh(tt - T/2)); fq = np.abs(np.fft.rfft(q)*L/n)**2
    w = 2*np.pi*np.arange(len(fq))/L; return np.trapezoid(w*fq, w)
show("held apart: growth per e-fold of T (target 2)", (hold(400) - hold(100))/np.log(4), 2, 1e-2)

print("5. Constant difference switched on for time t at any temperature (Q0295)")
for tb in (.1, 1, 5):
    f1 = lambda w: 4*mp.sin(w*tb/2)**2/w*2/mp.expm1(w)
    num = mp.quad(f1, list(mp.linspace(0, 60, 61)))
    show(f"thermal part, t/beta = {tb}", num, 2*mp.log(mp.sinh(mp.pi*tb)/(mp.pi*tb)), 1e-8)
ser = lambda z: 1 + z**2/3 - z**4/45 + 2*z**6/945                   # 2504.11991, appendix C, N_4
show("x coth x vs the four published N_4 terms at x=0.2", .2/np.tanh(.2), ser(.2), 1e-8)

print("6. 2309.07236, spin-1/2 loop: its rate integrated over 0..tau, cut at f = 1/tau")
w2 = lambda f: 4*mp.sin(mp.pi*f)**2/(2*mp.pi)/f**5                   # times cosh - cos(2 pi f - phi) sinh
edge = list(range(1, 41))
C = -mp.quad(w2, edge); S = mp.quad(lambda f: w2(f)*mp.cos(2*mp.pi*f), edge); Z = mp.quad(lambda f: w2(f)*mp.sin(2*mp.pi*f), edge)
k = float(1/(8*mp.pi))                                              # to the units (1/pi) kappa^2 m^2 ... of its appendix E
print(f"   ours: -(1/pi)[{-float(C)*k:.5f} cosh + {-float(S)*k:.6f} cos(phi) sinh + {-float(Z)*k:.6f} sin(phi) sinh]")
print("   its appendix E:  0.0022, 8.5e-4, -8.4e-4 (with e^{2r} for cosh and sinh)")
ci = mp.ci; pi = mp.pi; pre = pi/6
pc, ps, pz = -(3 - 4*pi**2*(-1 + ci(2*pi)))*pre, (3 - 4*pi**2*(-7 - ci(2*pi) + 8*ci(4*pi)))*pre, pi*(18 - 14*pi**2)*pre
amp = lambda a, b: mp.sqrt(a*a + b*b)
print(f"   angle part / steady part: ours {float(amp(S, Z)/abs(C)):.3f} (below 1: never changes sign)"
      f", its main-text closed form {float(amp(ps, pz)/abs(pc)):.2f} (above 1: changes sign)")
q0 = lambda rr: (pc*mp.cosh(2*rr) + pz*mp.sinh(2*rr))
q1 = lambda rr: (C*mp.cosh(2*rr) + Z*mp.sinh(2*rr))
print(f"   phi = pi/2: main text / direct integral = {float(q0(1.2)/q1(1.2)):.0f} at r = 1.2;"
      f" same blur needs r = {float(mp.findroot(lambda z: q1(z) - q0(1.2), 5)):.2f}")
print("FAILURES:", bad)
