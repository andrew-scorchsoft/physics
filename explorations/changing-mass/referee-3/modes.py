"""Averaged rules, spatial mode by spatial mode. Units M=1, labels a=1 -> b=2.
psi_q(t) = int ds khat_{ref(t)}(q,t-s) [ w(s) - (mu(s)-ref(t)) psi_q(s) ]
ref = mu(t): frozen rule; ref = const: constant-kernel rivals; ref = 0: step by step.
khat(q,T) = (2pi/q)[H(T)kbar(0) + int_0^T H(sqrt(T^2-tau^2)) kbar'(tau) dtau], H(r)=2(sin qr - qr cos qr)/q^2."""
import numpy as np
from scipy.special import j1, gammaln
def f(n, mu, rho):
    m = np.sqrt(mu); t = (24*np.maximum(n, 1e-300)/(np.pi*rho))**.25
    return np.where(m*t < 1e-6, mu/(8*np.pi), m*j1(m*t)/(4*np.pi*t)) if mu > 0 else 0*n
FIX = False   # True: scale the link term by (1 - kappa), which removes the false massless part
def kprime(tau, mu, rho, link=True):
    """d kbar/d tau and kbar(0); d/dlam E g(N) = E[g(N+1)-g(N)]"""
    lam = np.pi*rho*tau**4/24; dl = np.pi*rho*tau**3/6; A = np.sqrt(rho)/(2*np.pi*np.sqrt(6))
    if FIX: from kappa import kappa_log; A *= 1-kappa_log(mu, rho)
    out = np.zeros_like(tau); lo = lam <= 100
    n = np.arange(0, 260.); g = f(np.arange(0, 261.), mu, rho); L = lam[lo][:, None]
    P = np.exp(n*np.log(np.maximum(L, 1e-300)) - L - gammaln(n+1)); P[lam[lo] == 0] = 0; P[lam[lo] == 0, 0] = 1
    out[lo] = -P@(g[1:]-g[:-1])
    if (~lo).any() and mu > 0:
        L = lam[~lo][:, None]; x = np.arange(-9, 9.01, .125); n = np.maximum(L + np.sqrt(L)*x, 0)
        lp = n*np.log(L)-L-gammaln(n+1); W = np.exp(lp); W /= W.sum(1, keepdims=True)
        # E[(N-lam) g(N)]/lam = E[g(N+1)-g(N)]
        out[~lo] = -(W*(n-L)*f(n, mu, rho)).sum(1)/L[:, 0]
    if link: out -= A*np.exp(-lam)
    return out*dl, (A if link else 0) - mu/(8*np.pi)
def blobs():
    # spatial profile (1-(r/2)^2)^2, r<2, and time profile (1-t^2)^2, |t|<1, each normalised
    x, wx = np.polynomial.legendre.leggauss(60); r = 1+x
    p = 4*np.pi*r*r*(1-r*r/4)**2*wx; p /= p.sum()
    S = lambda q: (p[None]*np.sinc(q[:, None]*r[None]/np.pi)).sum(1)
    return S
def wt(t): return np.where(np.abs(t) < 1, 15/16*(1-t*t)**2, 0)
def solve(mufun, Tmax, rho, ref=None, h=.05, nq=160, qmax=7., drift=False, qs=None, raw=False):
    """returns detector signal D(T) at T=grid for the averaged rule and the true wave"""
    t = np.arange(round((Tmax+2.0001)/h)+1)*h - 1.; Nt = len(t); sub = 2; tau = np.arange(sub*(Nt-1)+1)*h/sub
    x, wq = np.polynomial.legendre.leggauss(nq); q = (x+1)/2*qmax; wq = wq/2*qmax
    if qs is not None: q = np.array(qs); wq = np.ones(len(q))
    mu = mufun(t); refs = mu if ref is None else np.full(Nt, float(ref))
    if ref is None and hasattr(mufun, 'mid'): refs = np.where(np.abs(t-mufun.ts) < 1e-6, mufun.a, mu)   # field just before the switch; without this the error is O(h)
    u, inv = np.unique(refs, return_inverse=True)
    KP = np.empty((len(tau), len(u))); K0 = np.empty(len(u))
    for i, m in enumerate(u): KP[:, i], K0[i] = kprime(tau, m, rho)
    lag = t-t[0]; r = np.sqrt(np.maximum(lag[:, None]**2-tau[None]**2, 0)); inside = tau[None] <= lag[:, None]+1e-9
    w = wt(t); psi = np.zeros((len(q), Nt)); tru = np.zeros((len(q), Nt))
    for iq, Q in enumerate(q):
        H = lambda r: 2*(np.sin(Q*r)-Q*r*np.cos(Q*r))/Q**2
        khat = 2*np.pi/Q*(H(lag)[:, None]*K0[None] + (H(r)*inside*(h/sub))@KP)   # lag x label
        p = psi[iq]
        if ref is None and len(u) > 2:
            Kr = khat.T
        for i in range(1, Nt):
            kk = khat[i::-1, inv[i]]                       # lag i..0 -> s = 0..i
            p[i] = h*np.dot(kk, w[:i+1]-(mu[:i+1]-refs[i])*p[:i+1])
    # true wave by RK4 for all modes at once (steps of h/4)
        # done below
    ns = 8; dt = h/ns; y = np.zeros((2, len(q))); 
    side = getattr(mufun, 'mid', mufun)
    def F(y, tt, m): return np.array([y[1], wt(np.array(tt))-(q*q+m)*y[0]])
    for i in range(1, Nt):
        for k in range(ns):
            t0 = t[i-1]+k*dt; m0, m1, m2 = (side(t0+dt/2),)*3 if hasattr(mufun, 'mid') else (mufun(t0), mufun(t0+dt/2), mufun(t0+dt))
            a = F(y, t0, m0); b = F(y+dt/2*a, t0+dt/2, m1); c = F(y+dt/2*b, t0+dt/2, m1); d = F(y+dt*c, t0+dt, m2)
            y = y+dt/6*(a+2*b+2*c+d)
        tru[:, i] = y[0]
    if qs is not None: return t, psi, tru
    S = blobs()(q); W = wq*q*q/(2*np.pi**2)*S*S
    nw = round(1/h); wd = wt(np.arange(-nw, nw+1)*h)*h
    det = lambda A: np.convolve(W@A, wd, 'valid')
    if raw: return t, (wq*q*q/(2*np.pi**2)*S)@psi, (wq*q*q/(2*np.pi**2)*S)@tru   # unblurred receiver at the centre
    return t[nw:-nw], det(psi), det(tru)
class Switch:
    def __init__(s, ts, a=1., b=2.): s.ts, s.a, s.b = ts, a, b
    def __call__(s, t): return np.where(np.abs(t-s.ts) < 1e-6, (s.a+s.b)/2, np.where(t < s.ts, s.a, s.b))
    def mid(s, t): return s.a if t < s.ts else s.b
def drift(T, a=1., b=2.): return lambda t: a+(b-a)*np.clip(t/T, 0, 1)
def amp(x, h, m, i):
    n = int(round(2*np.pi/m/h)); return np.sqrt(2*np.mean(x[i-n+1:i+1]**2))
