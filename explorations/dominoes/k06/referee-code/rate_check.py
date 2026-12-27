"""Referee: lambda_1 of the full-range operator, sandwiched. No shooting and no full-range matrix.
Lower: sup over constant kappa of min_phi (kappa s - kappa^2 sigma^2/2)  (supermartingale exp(-kappa phi)).
Upper: lowest eigenvalue on a window with absorbing ends (cutting the range can only raise the rate),
       from a finite-difference symmetric matrix in y = int dphi/sigma, H = -d^2/2 + c^2/2 + c_y/2, c = s/sigma - sigma_phi/2."""
import numpy as np, sys
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import interp1d
from scipy.optimize import minimize_scalar
from rebuild import M, T, sds
for c in sys.argv[1:] or T:
    m = M(c); q = m.q
    x = np.unique(np.concatenate([np.linspace(0, .86, 200001), np.linspace(.85, .90, 1000001), np.linspace(.9, m.o[-1, 0], 200001)]))
    s = np.array([sds(y, q)[0] for y in x])
    L = -np.concatenate([[0], np.cumsum((s[1:] + s[:-1])/2*np.diff(x))]) + np.interp(0, m.o[:, 0], m.o[:, 2])
    sg = np.sqrt(np.exp(L)/(3 - s*s/2))/2/np.pi
    j = np.argmin(s/sg); k0 = s[j]/sg[j]**2
    r = minimize_scalar(lambda k: -np.min(k*s - k*k*sg**2/2), bounds=(.9*k0, 1.1*k0), method='bounded', options=dict(xatol=1e-9*k0))
    out = []
    for half in (400, 1500):
        for n in (30001, 60001):
            y = np.linspace(-half, half, n); d = y[1] - y[0]; ph = x[j] + sg[j]*y
            S = np.array([sds(p, q)[0] for p in ph]); lg = np.interp(ph, x, np.log(sg)); sig = np.exp(lg)
            # sigma varies by less than 1e-7 of itself across the window; keep it in s/sigma, drop its derivative
            C = S/sig; W = C*C/2 + np.gradient(C, d)/2
            out.append(eigh_tridiagonal(1/d**2 + W, -.5/d**2*np.ones(n-1), select='i', select_range=(0, 0))[0][0])
    mask = (x > .8)
    print(f"{c:9s} min s/sig {s[j]/sg[j]:.3f} at {x[j]:.6f} (over 0..end)  lower {-r.fun:.4f}  upper: " + ' '.join('%.4f' % o for o in out), flush=True)
