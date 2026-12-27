"""K06: lowest Fokker-Planck rate over the FULL range, phi_CMB = 0 to the end of inflation.
Backward operator: L g = s(phi) g' + (sigma(phi)^2/2) g'', sigma = H/2pi varying along the potential.
A. Shooting. Solve L g = -lam g from a reflecting wall at the CMB end; lam > lambda_1 exactly when g reaches zero
   before the end. Each cell is solved exactly for constant s, sigma.
B. Matrix. Schrodinger form -1/2 d^2/dy^2 + W in y = integral dphi/sigma, absorbing at both ends; Sturm count.
C. Rigorous bound: for any constant kap > 0, lambda_1 >= min over phi of (kap s - kap^2 sigma^2/2)."""
import json, sys
import numpy as np
from numba import njit
from model import solve, slope, dslope

@njit(cache=True, error_model='numpy')
def table(q, lnV0, p0, pend, h):
    """Cell-centre a = s/sigma and sigma, integrating ln V along phi, for cells of width h (in M_Pl)."""
    n = int((pend - p0)/h); a = np.empty(n); sg = np.empty(n); L = lnV0
    for i in range(n):
        s = slope(p0 + (i + .5)*h, q); L -= s*h
        sg[i] = np.exp(0.5*(L + s*h/2 - np.log(3 - s*s/2)))/(2*np.pi); a[i] = s/sg[i]
    return a, sg

@njit(cache=True)
def survives(a, sg, h, lam):
    """Shoot g from g' = 0 at the CMB end (stable in this direction). True if g > 0 all the way, i.e. lam < lambda_1.
    In x = phi/sigma: g'' + 2 a g' + 2 lam g = 0, solved exactly in each cell; common factors are dropped."""
    g, dg = 1.0, 0.0                                     # dg = dg/dphi
    for i in range(len(a)):
        d = h/sg[i]; u = dg*sg[i] + a[i]*g; w = a[i]*a[i] - 2*lam; r = np.sqrt(abs(w))
        if r*d < 1e-6: C, S = 1.0, d
        elif w > 0: e = np.exp(-2*r*d); C, S = (1 + e)/2, (1 - e)/(2*r)
        else: C, S = np.cos(r*d), np.sin(r*d)/r
        g, u = g*C + u*S, g*w*S + u*C
        if not g > 0: return False
        dg = (u - a[i]*g)/sg[i]/g; g = 1.0
    return True

@njit(cache=True, error_model='numpy')
def schrod(q, lnV0, p0, pend, sg0, dy):
    """Potential W(y) = c^2/2 + c_y/2 on a uniform grid in y = integral dphi/sigma, with c = s/sigma - sigma_phi/2."""
    n = int(1.2*(pend - p0)/(sg0*dy)); W = np.empty(n); L = lnV0; p = p0; m = 0
    while p < pend and m < n:
        s = slope(p, q); sg = np.exp(0.5*(L - np.log(3 - s*s/2)))/(2*np.pi); ds = dslope(p, q)
        # sigma_phi/sigma = -s/2 + s ds/(6 - s^2); its own derivative is second order in sigma and dropped
        sp = sg*(-s/2 + s*ds/(6 - s*s)); c = s/sg - sp/2
        W[m] = c*c/2 + (ds - s*sp/sg)/2; m += 1
        pm = p + sg*dy/2; L -= slope(pm, q)*sg*dy; p += sg*dy
    return W[:m]

@njit(cache=True, error_model='numpy')
def sturm(W, dy, lam):
    """Eigenvalues of -1/2 d^2/dy^2 + W below lam, psi = 0 at both ends (0 means lambda_1 >= lam)."""
    cnt = 0; d = np.inf; o = 1/(4*dy**4)
    for w in W:
        d = 1/dy**2 + w - lam - o/d
        if d < 0: cnt += 1
        if d == 0: d = 1e-300
    return cnt

def bisect(ok, lo, hi, n=26):
    for _ in range(n):
        c = (lo + hi)/2
        if ok(c): lo = c
        else: hi = c
    return lo

if __name__ == '__main__':
    r = json.load(open('tuned.json'))
    print('conv       alpha  (min s/sigma)^2/2 | A shooting, cells sigma/2, sigma/4 | B matrix, dy 1/4, 1/8 | C rigorous | cells')
    for conv in sys.argv[1:] or r:
        t = r[conv]; q = np.array(t['q']); m = solve(q, t['lnV0']); b = m['bg']; sig = t['sigma']
        V0 = np.interp(0.0, b[:, 0], b[:, 2]); pend = b[-1, 0]; A, B = [], []
        for f in (0.5, 0.25):
            a, sg = table(q, V0, 0.0, pend, f*sig); hi = a.min()**2
            A.append(bisect(lambda l: survives(a, sg, f*sig, l), 0, hi))
        for dy in (0.25, 0.125):
            W = schrod(q, V0, 0.0, pend, sg.min()*1.0, dy)
            B.append(bisect(lambda l: sturm(W, dy, l) == 0, 0, hi, 22))
        s = a*sg; C = max(np.min(k*s - k*k*sg**2/2) for k in np.linspace(.95, 1.02, 8)*a.min()/sig)
        print(f"{conv:9s} {t['alpha']:6.2f} {a.min()**2/2:12.4f}       | {A[0]:10.4f} {A[1]:10.4f}          | {B[0]:9.4f} {B[1]:9.4f}   | {C:8.3f}  | {len(a):.1e}", flush=True)
