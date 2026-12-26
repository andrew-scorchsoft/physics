"""Least wave energy over EVERY blur shape R(k) >= 0 and EVERY noise function N(k), given the force test.
least_q in blur.py grows with the integral of k R(k) (Pathfinder) or of k^2 R |m| sqrt(F) (sodium). Both are linear in R.
The balance's torque is linear in R too. So the smallest value is a convex problem: minimise a linear cost with chi-squared
at most 6.17 above Newton's. R is a chain of straight lines in log k. Offsets are linearised, then checked in full.
Needs THESIS and LEE_SRC, like force.py."""
import json, os, sys
import numpy as np
from scipy.optimize import minimize, brentq
import force as Fo, blur as B
F = Fo.F
KN = np.geomspace(1., 400., 40)*1e3                                       # knots, 1/m. R = 1 below the first, 0 beyond the last
def R_of(c, q): return np.interp(np.log(np.maximum(q, 1e-30)), np.log(KN), c, left=1., right=0.)
def hat(i):
    e = np.zeros(len(KN)); e[i] = 1
    return lambda q: 1 - np.interp(np.log(np.maximum(q, 1e-9)), np.log(KN/1e3), e, left=0., right=0.)
def cost(name):                                                           # linear cost: integral of k sqrt(weight) R = c . v + v0
    sw = np.sqrt(B.weight(name, False)); f = lambda c: B.integ(B.k*sw*R_of(c, B.k))
    z = f(np.zeros(len(KN))); return np.array([f(np.eye(len(KN))[i]) - z for i in range(len(KN))]), z
def build():
    ex = [Fo.change(hat(i), 1e9) for i in range(len(KN))]
    tail = Fo.change(lambda q: (q <= KN[-1]/1e3)*1., 1e9)                  # everything beyond the last knot removed
    c0, p, _ = F.solve(); D, S = F.D, F.S
    base = lambda p: p[1]*F.NEWTON(S + p[0], p[2])*F.OFF_N
    slope = (base(p + [1e-4, 0, 0]) - base(p))/1e-4
    err = np.sqrt(D["dN"]**2 + (F.dS[:, None]*slope)**2)
    r0 = np.concatenate([((D["N"] - base(p))/err).ravel(), (p - [0, 1, .0002])/F.SIG])
    J = [np.concatenate([(-(base(p + d) - base(p - d))/2/st*sg/err).ravel(), np.eye(3)[j]])
         for j, (st, sg) in enumerate(zip((1e-4, 1e-3, 5e-5), F.SIG)) for d in [np.eye(3)[j]*st]]
    T = [np.concatenate([(p[1]*e(S + p[0], p[2])/err).ravel(), np.zeros(3)]) for e in ex]          # effect of taking knot i away
    t = np.concatenate([(p[1]*tail(S + p[0], p[2])/err).ravel(), np.zeros(3)])
    J, T = np.array(J).T, np.array(T).T
    P = np.eye(len(r0)) - J @ np.linalg.pinv(J)                           # offsets fitted out
    return P @ (r0 - t), P @ T, P @ r0                                    # residual = first - second @ (1 - c)
def solve(name, rise=6.17):
    v, v0 = cost(name); a, T, r0 = build() if not _B else _B[0]; _B[:] = [(a, T, r0)]
    chi = lambda c: ((a - T @ (1 - c))**2).sum() - (r0**2).sum(); G = T.T
    def at(mu):
        f = lambda c: (mu*(v @ c)/v.max() + ((a - T @ (1 - c))**2).sum(), mu*v/v.max() + 2*G @ (a - T @ (1 - c)))
        c = np.exp(-(KN*30e-6)**2)
        for _ in range(3): c = minimize(f, c, jac=True, bounds=[(0, 1)]*len(KN), method="L-BFGS-B", options=dict(maxiter=20000, maxfun=40000, ftol=1e-13, gtol=1e-9)).x
        return c
    mu = np.exp(brentq(lambda m: chi(at(np.exp(m))) - rise, np.log(1e-2), np.log(1e9), xtol=1e-2)); c = at(mu)
    full = F.solve(Fo.change(lambda q: R_of(c, q*1e3), 1e9))[0] - Fo.C0
    q = B.RH**3/(6*np.pi**2)/B.TESTS[name][1]*(v @ c + v0)**2
    return c, chi(c), full, q
_B = []
if __name__ == "__main__":
    out = {}
    for name in ("pathfinder", "sodium"):
        c, lin, full, q = solve(name)
        print("%-10s least q %.3g (10^%.1f times the %.2f allowed). chi2 rise %.2f linear, %.2f full" % (name, q, np.log10(q/B.QB), B.QB, lin, full))
        print("  R at k (1/mm):", " ".join("%.0f:%.2f" % (x/1e3, y) for x, y in zip(KN, c)), flush=True)
        out[name] = dict(k_per_m=[round(x, 1) for x in KN], R=[round(x, 4) for x in c], least_q=float("%.4g" % q), chi2_rise_full=round(full, 2))
    json.dump(out, open(os.path.join(Fo.HERE, "../results/anyshape.json"), "w"), indent=1)
