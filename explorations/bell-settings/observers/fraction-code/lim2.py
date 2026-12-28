# Independent limit-model evaluation of the Theorem 2' protocol at the proof's parameters.
import numpy as np
from math import pi, sqrt, log, exp, lgamma
from scipy.special import erf
from scipy.integrate import quad
K = np.arange(1, 4001, 2).astype(float)
def T(th): th = np.mod(th + pi, 2*pi) - pi; return 1 - 2*np.abs(th)/pi
def r(S):
    # exact E T(S Z) by quadrature in real space
    if S == 0: return 1.0
    z = np.linspace(-12, 12, 200001); return float(np.trapezoid(T(S*z)*np.exp(-z*z/2), z)/sqrt(2*pi))
def ubar(Th, S):   # Th[k] = E_h T(k h) over the kept-block law
    return (8/pi**2*np.exp(-S**2*K**2/2)/K**2*Th).sum()
beta = (2/pi)**1.5
def run(l, c=None, kappa0=0.04):
    H = 2/sqrt(l)
    # kept block: h = H|g| conditioned on [2, 2pi-2]
    lo, hi = 2/H, (2*pi-2)/H
    xs = np.linspace(lo, hi, 400001); w = np.exp(-xs**2/2); Pk = 2*np.trapezoid(w, xs)/sqrt(2*pi)
    w /= w.sum()
    Th = np.array([(w*T(k*H*xs)).sum() for k in K])
    print('  max |E_h T(kh)| for k>2000:', np.abs(Th[1000:]).max())  # tail terms ~ e^{-S^2k^2/2}/k^2 tiny; set conservative later
    # side sum s = H * sum_{i>=2}|g_i| conditioned <= kappa0 ; density of sum of (l-1) half-normals
    a = kappa0/H
    y = np.linspace(0, a, 2001); dy = y[1]-y[0]
    hn = sqrt(2/pi)*np.exp(-y**2/2)
    dens = hn.copy()
    for _ in range(l-2): dens = np.convolve(dens, hn)[:len(y)]*dy
    Ps = np.trapezoid(dens, y); ws = dens/dens.sum()
    p = l*Pk*Ps
    if c is None: c = 0.0193*p
    nu = c*l**0.25*sqrt(2*H)
    # pass value: per axis (9r - u)/8, both axes same Sigma^2 = s/2 + nu^2
    vals = []
    for yy, ww in zip(y[::20], ws.reshape(-1)[::20]): pass
    sub = slice(None, None, 10)
    yy = y[sub]; wws = dens[sub]/dens[sub].sum()
    pv = 0
    for yv, wv in zip(yy, wws):
        S = sqrt(H*yv/2 + nu**2)
        # tail correction for k>4000 in u: |T|<=1 -> bound
        pv += wv*(9*r(S) - ubar(Th, S) - (8/pi**2)/(2*4000))/4
    fail = 2*r(nu)
    Sval = p*pv + (1-p)*fail
    return dict(l=l, H=H, p=p, Pk=Pk, Ps=Ps, c=c, nu=nu, passv=pv, fail=fail, viol=Sval-2)
for l in (2, 3):
    for c in (None, l**(-l/2)*exp(-6*l)):
        d = run(l, c)
        print({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in d.items()})
        print("  claimed: viol >=", f"{0.0441*d['p']:.4g}" if c is None else f"{2*c:.4g}", " formula bound:", f"{d['p']*(0.25-2.25*beta*sqrt(0.02)) - 2.25*beta*d['nu']:.4g}")
