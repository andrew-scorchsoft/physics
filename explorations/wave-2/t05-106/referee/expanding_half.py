"""Referee's counterexample for the expanding half, and a test of what exp(-k/2H) means.
Run: python expanding_half.py      (tau = -eta > 0, H = 1, helicity 2)

Functional F_{mu nu}(X) = int d^3x0 f^{ij}(x0) B_i B_j G(X.xi), with B_i the bracket of PROOF.md
section 2, xi the null vector of the boundary point x0, X.xi = (tau^2-r^2)/(2 tau) =: v.
For G = (v +- i0)^{-Delta-2}, Delta = 3/2+i nu, this is a massive spin-2 wave of the principal series.
For G supported in v > a > 0 it lives in the past of a compact set of the expanding half.
Helicity-2 transform:  phi(tau) = 2 pi tau int dz e^{-ikz} v^2 M(v), v = (tau^2-z^2)/(2 tau), M' = G.
"""
import numpy as np
from scipy.special import loggamma
ok = True
def rep(n, c, x=""):
    global ok; ok &= bool(c); print("PASS " if c else "FAIL ", n, x)

def bump(v, a, b):
    out = np.zeros_like(v); i = (v > a) & (v < b); s = (2*v[i]-a-b)/(b-a)
    out[i] = np.exp(-1/(1-s*s)); return out

gx, gw = np.polynomial.legendre.leggauss(3000)
def phi(tau, k, M):
    if tau <= 0: return 0.
    z = tau*gx; v = (tau*tau-z*z)/(2*tau)
    return 2*np.pi*tau*np.sum(gw*tau*np.cos(k*z)*v*v*M(v))

# 0. The one-dimensional formula against a brute three-dimensional integral of f^{ij}B_iB_j
a, b = 0.3, 1.5
Mf = lambda v: bump(v, a, b)
def G(v, h=1e-4): return (Mf(v+h)-Mf(v-h))/(2*h)
def brute(tau, k, n=700):
    # axisymmetric average over angle of (e.B.e*)^2 with B_ij = delta v + y_i y_j/tau
    x, w = np.polynomial.legendre.leggauss(n); z = tau*x; rho = tau*(x+1)/2
    Z, Rr = np.meshgrid(z, rho); W = np.outer(w*tau/2, w*tau)
    v = (tau**2-Z**2-Rr**2)/(2*tau); v = np.where(v > 0, v, 0)
    return np.sum(W*2*np.pi*Rr*np.cos(k*Z)*(v+Rr**2/(2*tau))**2*G(v))
t1, t2 = phi(2., 1.7, Mf), brute(2., 1.7)
rep("reduction to one dimension", abs(t1-t2) < 1e-3*abs(t1), f"{t1:.6f} {t2:.6f}")
rep("vanishes for tau < 2a (causal: no reach to the future of K)", phi(2*a-1e-6, 1.7, Mf) == 0, f"at tau=1.5: {phi(1.5,1.7,Mf):.4f}")

# 1. Rebuild phi from principal-series waves tau^{3/2}K_{i nu}(-+ i k tau) with explicit coefficients
MX, MW = np.polynomial.legendre.leggauss(1500)
def mellin(nu, M, a, b):
    x, w = MX, MW; v = (a+b)/2+(b-a)/2*x
    return np.sum(w*(b-a)/2*v**(-1)*np.exp((0.5+1j*nu)*np.log(v))*v*v*M(v))/(2*np.pi)
def coeff(nu, k, M, a, b):
    """v_+^{-bt} = (2 tau)^bt [(z^2+w_+^2)^{-bt} - (z^2+w_-^2)^{-bt}]/(2i sin(pi bt)), bt = 1/2+i nu,
    w_+- = -+ i tau.  sin(pi bt) = cosh(pi nu).  Exponentials combined in logs."""
    bt = 0.5+1j*nu; lc = np.pi*abs(nu)+np.log1p(np.exp(-2*np.pi*abs(nu)))-np.log(2)   # log cosh(pi nu)
    lg = np.log(8*np.pi**1.5/2)+bt*np.log(2)-loggamma(bt)+1j*nu*np.log(k/2)-lc
    m = mellin(nu, M, a, b)/2j
    return m*np.exp(lg-np.pi*nu/2), -m*np.exp(lg+np.pi*nu/2)
_t = np.linspace(0, 14, 14001)
def Kinu(nu, x, sign):
    """K_{i nu}(-i sign x), x > 0, by the integral over a tilted contour."""
    al = 0.12*np.tanh(_t); s = _t+1j*sign*al; ds = 1+1j*sign*0.12/np.cosh(_t)**2
    f = np.exp(1j*sign*x*np.cosh(s))*np.cos(nu*s)*ds; f[0] *= .5
    return np.sum(f)*(_t[1]-_t[0])
def rebuild(tau, k, M, a, b, top=60, dn=0.1):
    tot = 0
    for nu in np.arange(-top, top+dn/2, dn):
        cp, cm = coeff(float(nu), k, M, a, b)
        tot += dn*tau**1.5*(cp*Kinu(nu, k*tau, 1)+cm*Kinu(nu, k*tau, -1))
    return tot
for tau in (0.4, 1.5, 2.5):
    p = phi(tau, 1.7, Mf); er = [abs(rebuild(tau, 1.7, Mf, a, b, top=t)-p) for t in (30, 60, 120)]
    rep(f"principal-series expansion at tau={tau}: value {p:.5f}", er[2] < 1e-3 and er[2] < er[0],
        "error with masses up to 30, 60, 120: "+" ".join("%.0e" % q for q in er))
cs = [max(map(abs, coeff(float(n), 1.7, Mf, a, b))) for n in (0, 20, 40, 80, 160)]
rep("coefficients fall fast with mass, so |g|^2 <= c D with D finite and invariant", cs[-1] < 1e-3*cs[0] and cs == sorted(cs, reverse=True), " ".join("%.1e" % c for c in cs))

# 2. Size of the allowed response at large k.  D_k = int d nu |<wave,beta>|^2 (nu in R, flat weight),
#    |g|^2 <= N D_k with N = int |c_+(nu)+c_+(-nu)|^2+|c_-|^2 ... /4 (waves even in nu).
def ratio(k, wid, dn=0.25):
    v0 = 0.5; w = 1.5/k; aa, bb = v0-w, v0+w
    M = lambda v: bump(v, aa, bb)
    t = np.linspace(2-4*wid, 2+4*wid, 1601); dt = t[1]-t[0]
    z = np.sqrt(t*t-2*t*v0)
    beta = np.exp(-((t-2)/wid)**2/2)*np.cos(k*z)
    ph = np.array([phi(x, k, M) for x in t]); g = np.sum(ph*beta)*dt
    top = 8*k; N = D = 0
    # wave tau^{3/2} K_{i nu}(i k tau) = int_0^inf e^{-i k tau cosh s} cos(nu s) ds (regularised by packet)
    s = np.linspace(0, 6, 6001); ds = s[1]-s[0]
    B = np.array([np.sum(beta*t**1.5*np.exp(-1j*k*t*np.cosh(q)))*dt for q in s])
    ws = np.ones_like(s); ws[0] = .5
    for nu in np.arange(dn/2, top, dn):
        c1, c2 = coeff(float(nu), k, M, aa, bb), coeff(float(-nu), k, M, aa, bb)
        if abs(c1[0]+c2[0])+abs(c1[1]+c2[1]) < 1e-14 and nu > 5*k: break
        I = np.sum(ws*B*np.cos(nu*s))*ds
        D += dn*2*abs(I)**2; N += dn*(abs(c1[0]+c2[0])**2+abs(c1[1]+c2[1])**2)
    return abs(g), np.sqrt(N), np.sqrt(D)
print("  k/H   |response|/(sqrt(N) sqrt(D))     exp(-k/2H)     [packet lasts 1/(5H)]")
R = []
for k in (10, 20, 40, 80):
    g, N, D = ratio(k, 0.1); R.append(g/N/D); print(f"  {k:4d}   {R[-1]:.3e}   (sqrt D = {D:.2e})   {np.exp(-k/2):.1e}")
rep("a causal expanding-half response at wavenumber k is not suppressed like exp(-k/2H)", all(1.001 >= r > 0.01 for r in R))

# 3. Theorem 2's packet with a different width: amplitude in the graviton kernel, exact Gaussian integral
print("  graviton amplitude per unit L2 norm of a real Gaussian packet at physical k = q H, width w in k*eta")
for q in (20, 80, 320):
    row = []
    for w in (1., 3., q**.5):
        s = np.linspace(-q-10*w, min(0, -q+10*w), 200001); ds = s[1]-s[0]
        b_ = np.exp(-(s+q)**2/(2*w*w)); b_ /= np.sqrt(np.sum(b_**2)*ds)
        row.append(abs(np.sum((1+1j*s)*np.exp(-1j*s)*b_)*ds)/q)
    print(f"   q={q:4d}  w=1: {row[0]:.2e}   w=3: {row[1]:.2e}   w=sqrt(q) (the author's): {row[2]:.2e}")
    if q == 320: rep("suppression is set by the packet's duration, not by k/H alone", row[0] > 0.1)
raise SystemExit(not ok)
