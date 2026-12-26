"""A floor under anyshape.py that no finer detail can lower. Weak duality for its linear problem.
Taking away 1 - R(k) of the pull shifts the balance's data by T(1 - R), offsets fitted out. A shape that fits has
|a - T(1 - R)| <= rho. For any vector m, with shadow s = T'm, and any R from 0 to 1,
    cost(R) >= s.R - excess = sum s - m.T(1 - R) - excess >= sum s - m.a - rho |m| - excess,
where excess is the sum of s - v over the k where the shadow tops the cost v.
So every allowed m gives a floor for every R(k) on that grid. It needs no minimum to have been found.
    python dual.py build N j 3 DIR     (j = 0, 1, 2: works out a third of the N columns each and saves them in DIR)
    python dual.py floor N DIR
Needs THESIS and LEE_SRC."""
import os, sys
import numpy as np
from scipy.optimize import lsq_linear, brentq
import anyshape as A, blur as B, force as Fo
F = Fo.F
def build(n, j, m, where):
    A.KN = np.geomspace(1., 400., n)*1e3; p = F.solve()[1]; ids = list(range(j, n, m))
    np.savez(os.path.join(where, "col_%d_%d.npz" % (n, j)), ids=ids, v=np.array([Fo.change(A.hat(i), 1e9)(F.S + p[0], p[2]) for i in ids]))
def load(n, where):
    col = {}
    for j in range(3):
        z = np.load(os.path.join(where, "col_%d_%d.npz" % (n, j))); col.update(zip(z["ids"].tolist(), z["v"]))
    A.KN = np.geomspace(1., 400., n)*1e3; real, i = Fo.change, [-1]
    def saved(R, reach):
        i[0] += 1; k = i[0]; return (lambda s, e: col[k]) if k < n else real(R, reach)
    Fo.change = saved
    try: return A.build()
    finally: Fo.change = real
def floor(a, T, r0, name, rise=6.17, most=None):
    """R runs from 0 to 1, or from -most to most. The energy goes with |R|. Also returns the energy of the best shape found, from an exact active-set solver, and its R(k)."""
    v, v0 = A.cost(name); rho = np.sqrt((r0**2).sum() + rise); sc = v.max(); v = v/sc; one = np.ones(len(v))
    if most: M, u, top = np.hstack([T, -T]), np.append(v, v), most        # R = up - down, both from 0 to most
    else: M, u, top = T, v, 1
    def best(w):                                                          # least chi-squared + (w cost)^2, 0 <= R <= 1
        c = lsq_linear(np.vstack([M, w*u]), np.append(T @ one - a, 0), (0, top), method="bvls", tol=1e-14, max_iter=5000).x
        if most: c = c[:len(v)] - c[len(v):]
        return c, a - T @ (one - c)
    w = np.exp(brentq(lambda y: np.linalg.norm(best(np.exp(y))[1]) - rho, np.log(1e-6), np.log(1e8), xtol=1e-6)); c, res = best(w)
    m, s = -res, -T.T @ res; low = 0
    for t in np.geomspace(1e-3, 1e3, 6001)*(v @ abs(c))/max(s @ c, 1e-300):    # any length of m will do. Where its shadow tops the cost, pay the excess
        low = max(low, t*(s.sum() - m @ a - rho*np.linalg.norm(m)) - top*np.maximum((abs(t*s) if most else t*s) - v, 0).sum())
    e = lambda x: B.RH**3/(6*np.pi**2)/B.TESTS[name][1]*(x*sc + v0)**2
    return e(low), e(v @ abs(c)), c
if __name__ == "__main__":
    if sys.argv[1] == "build": build(*map(int, sys.argv[2:5]), sys.argv[5])
    else:
        n = int(sys.argv[2]); M = load(n, sys.argv[3])
        for name in ("pathfinder", "sodium"):
            q, found, c = floor(*M, name); full = F.solve(Fo.change(lambda k: A.R_of(c, k*1e3), 1e9))[0] - Fo.C0
            print("%3d steps in k, %-10s no shape below %.4g (10^%.2f times the %.2f allowed), best found %.4g. Its chi-squared rise in the full fit is %.1f" %
                  (n, name, q, np.log10(q/B.QB), B.QB, found, full), flush=True)
            q, found, c = floor(*M, name, most=10)
            print("             the same with R from -10 to 10: no shape below %.4g (10^%.2f), best found %.4g" % (q, np.log10(q/B.QB), found), flush=True)
