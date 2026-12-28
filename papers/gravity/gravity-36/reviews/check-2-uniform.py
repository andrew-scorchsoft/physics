"""Check 2, sections 4 and 6: the four uniform modes of the flag-space family, from a five-dimensional potential.
numpy only, about three seconds. Usage: python3 check-2-uniform.py
It uses no fluctuation equations. L = R - x' K x' - V(x) for x = (log A1, log A2, log A3, chi), with
G = sum_a g_a j_b j_c (a, b, c all different), g_a = f_a A_b A_c / A_a + 4 chi. The 4 chi is d(chi psi~), from (3.3b) of 2610.08939,
so the flux numbers stay fixed. With chi put at its minimum this is that paper's three-scalar potential."""
import numpy as np
np.set_printoptions(precision=4, suppress=True)
def shape(u):
    if np.isinf(u): A = np.array([4., 1., 1.])/6
    else:
        e2 = (u*u-8*u+720)/4/(u*u+512); e3 = (u-26)*(u*u-88*u+2800)/54/(u-48)/(u*u+512)
        A = np.sort(np.roots([1, -1, e2, -e3]).real)[::-1]
    return A
ric = lambda A: np.array([(2*A[a]**2 - (A**2).sum() + 6*np.prod(A)/A[a]) for a in range(3)])/np.prod(A)     # their (3.16)
def fluxes(A):
    """f_a from R_aa = (1/3) sum x - x_a/2, x_a = f_a^2/A_a^2, with signs so that the f_a add up to zero."""
    r = ric(A); S = 2*r.sum()                              # sum over a gives sum r = S/2
    f = A*np.sqrt(np.maximum(2*(S/3 - r), 0))
    best = min(((abs(f@s), s) for s in np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]])), key=lambda t: t[0])
    return f*best[1], best[0]/abs(f).max()
def setup(A):
    f, gap = fluxes(A); g0 = f*np.prod(A)/A**2
    def V(x, chi_free=True):
        B = np.exp(x[:3]); v = np.prod(B); w = B**2/v**2    # |j_b j_c|^2 = 1/(A_b A_c)^2
        chi = x[3] if chi_free else -(g0*w).sum()/(4*w.sum())
        return v**(-2/3)*(-2*ric(B).sum() + .5*((g0 + 4*chi)**2*w).sum())
    K = np.zeros((4, 4)); K[:3, :3] = np.eye(3)/2 + np.ones((3, 3))/3; K[3, 3] = 2/np.prod(A)    # |psi~|^2 = 4/(A1A2A3)
    return V, K, np.append(np.log(A), 0.), gap
def hess(V, x, h=2e-3):
    n = len(x); e = np.eye(n)*h
    f = lambda a, b: (V(x+a+b) - V(x+a-b) - V(x-a+b) + V(x-a-b))/(4*h*h)
    H = lambda t: np.array([[(V(x+t*(e[i]+e[j])) - V(x+t*(e[i]-e[j])) - V(x-t*(e[i]-e[j])) + V(x-t*(e[i]+e[j])))/(4*t*t*h*h) for j in range(n)] for i in range(n)])
    return (4*H(1.) - H(2.))/3
def masses(u, vectors=False):
    V, K, x, gap = setup(shape(u)); e = np.eye(4)*1e-5
    grad = max(abs(V(x+a) - V(x-a))/2e-5 for a in e); assert grad < 1e-6*abs(V(x)) and gap < 1e-6, (u, grad, gap)
    m4, vec = np.linalg.eig(np.linalg.solve(2*K, hess(V, x))); o = np.argsort(m4.real); m4 = m4.real[o]*(-12/V(x))
    V3 = lambda y: V(np.append(y, 0), False)
    m3 = np.sort(np.linalg.eigvals(np.linalg.solve(2*K[:3, :3], hess(V3, x[:3]))).real)*(-12/V(x))
    return (m4, m3, vec[:, o].real) if vectors else (m4, m3)
if __name__ == "__main__":
    tip1, tip2 = 36 - 4*31**.5, 36 + 4*31**.5
    for n, u in (("K-E", 8.), ("end 1", tip1-1e-9), ("end 2", tip2+1e-9), ("p2", 59.2867), ("p1", 385.968), ("(4,4)", np.inf)):
        A = shape(u); m4, m3 = masses(u); print("%-6s u = %-8.4g A3/A = %s  four modes %s  their three %s" % (n, u, A[0]/A, m4, m3))
    m4, m3, vec = masses(8., True); print("K-E, the mode at -4 in (dlogA_big, dlogA, dlogA, chi):", vec[:, 0]/abs(vec[:, 0]).max())
    # transverse primitive invariant two-forms at (1, 1, 2): w = sum x_a j_a, dw = (sum x) psi, d*(dw) = 4 (sum x) sum A_a^2 j_a/(A1A2A3), up to sign
    A = np.array([2., 1., 1.]); L = 4*np.outer(A**2, np.ones(3))/np.prod(A); ev, w = np.linalg.eig(L); i = np.argmax(ev.real)
    v = w[:, i].real; s = np.array([-1, 1, 1])               # Kahler form -2 j_big + j + j, in the signs of (3.2a)
    print("K-E, invariant two-forms: eigenvalue %.6g = %.6g c^2; trace with the Kahler form %.1e; mass from 2 lam + 4 - 2 sqrt(16 lam + 4): %.6g" % (ev[i].real, ev[i].real/(ric(A)[0]/2), (v*s/A).sum(), 2*6+4-2*(16*6+4)**.5))
    for name, k in (("four modes", 0), ("their three", 1)):
        fn = lambda u: masses(u)[k][0] + 4; cuts = []
        for lo, hi in ((8.001, tip1-1e-6), (tip2+1e-6, 5000.)):
            grid = np.exp(np.linspace(np.log(lo), np.log(hi), 160)); val = [fn(u) for u in grid]
            for a, b, x, y in zip(grid, grid[1:], val, val[1:]):
                if x*y < 0:
                    for _ in range(45):
                        c = (a+b)/2
                        if fn(c)*x > 0: a = c
                        else: b = c
                    cuts.append("%.4f (%s)" % (a, "goes below" if x > 0 else "comes back above"))
            i = int(np.argmin(val)); print("  %s, u from %.2f to %.0f: starts at %.4f, ends at %.4f, lowest %.4f near u = %.2f, A3/A = %s" % (name, lo, hi, val[0]-4, val[-1]-4, val[i]-4, grid[i], shape(grid[i])[0]/shape(grid[i])))
        print("  crosses -4 at u =", ", ".join(cuts))
