"""K06: the eternal-inflation test on a potential we didn't design: the 'smoothed cusp' of arXiv:2612.03968, its Eq. for V(phi; a).
Prints n_s, r, peak power (slow roll) against their table, then the rate over pivot -> end of inflation:
lower = proved slope bound (sup over constant kappa of min[kappa s - kappa^2 sigma^2/2]); upper = lowest rate on a window round the slowest point."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import minimize_scalar
L, D, E = 1.23, 3e-4, .0272
def V(p, a):                                              # V, V'/V, (V'/V)'
    x = p/L - 1; R = np.sqrt(x*x + D*D); y = x*(R - D) + np.sqrt(1 + D*D) - D + a*(x + 1)
    y1 = (R - D + x*x/R + a)/L; y2 = (3*x/R - x**3/R**3)/L**2; e = np.exp(-8*(p - 3.65)); g = 1/(1 + e)
    v = 1 - (1 + y)**-2 + E*g; v1 = 2*y1*(1 + y)**-3 + 8*E*g*(1 - g)
    v2 = 2*y2*(1 + y)**-3 - 6*y1**2*(1 + y)**-4 + 64*E*g*(1 - g)*(1 - 2*g)
    return v, v1/v, v2/v - (v1/v)**2
print('C_c    a          pivot phi  n_s(SR)  r(SR)   peak P(SR) | theirs: n_s, r, peak   | s_min/sigma   lambda_1: lower   upper')
for Cc, a, ref in ((.45, 2.23e-4, '1.090 0.065 3.9e-3'), (.55, 1.285e-4, '0.976 0.031 5.5e-3'), (.60, 1.12e-4, '0.907 0.033 7.8e-3')):
    f = lambda N, Y: [Y[1], -(3 - Y[1]**2/2)*(Y[1] + V(Y[0], a)[1])]
    end = lambda N, Y: Y[1]**2/2 - 1
    end.terminal = True
    o = solve_ivp(f, (0, 400), [4.6, -V(4.6, a)[1]], events=end, rtol=1e-9, atol=1e-12, max_step=.05, method='LSODA')
    Ns, ph = o.t, o.y[0]; ps = np.interp(Ns[-1] - 60, Ns, ph); assert (np.diff(ph) < 0).all()
    v, s, ds = V(ps, a); V0 = 2.1e-9*24*np.pi**2*(s*s/2)/v                     # amplitude fixed at the pivot, slow roll
    ns, r = 1 - 3*s*s + 2*(ds + s*s), 8*s*s
    x = np.unique(np.concatenate([np.linspace(ph[-1], ps, 400001), np.linspace(L*(1 - .01), L*(1 + .01), 400001)]))
    v, s, ds = V(x, a); sg = np.sqrt(V0*v/3)/2/np.pi; assert (s > 0).all()
    j = np.argmin(s/sg); k0 = s[j]/sg[j]**2
    lo = -minimize_scalar(lambda k: -np.min(k*s - k*k*sg**2/2), bounds=(.5*k0, 1.5*k0), method='bounded', options=dict(xatol=1e-9*k0)).fun
    y = np.linspace(-600, 600, 60001); d = y[1] - y[0]; c = V(x[j] + sg[j]*y, a)[1]/sg[j]
    up = eigh_tridiagonal(1/d**2 + c*c/2 + np.gradient(c, d)/2, -.5/d**2*np.ones(len(y) - 1), select='i', select_range=(0, 0))[0][0]
    print(f'{Cc:.2f}  {a:.3e}  {ps:.4f}     {ns:.3f}    {r:.4f}  {np.max(sg**2/s**2):.2e}   | {ref}  | {s[j]/sg[j]:7.2f}      {lo:9.2f}  {up:9.2f}')
