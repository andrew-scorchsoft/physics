#!/usr/bin/env python3
"""Referee check of D-VACUUM.md's ghost lemma, written from the actions in 1107.0961, not from d_ghost.py.  About 1 min.
Signature (+,-,-,-). Lagrangian L = -(M^2/2)R[EK sign] - eps(Q_n), so gravitons and ordinary matter are healthy.
xi_n = d eps/d(Q_n^2), E2 = d^2 eps/d(Q^2)^2. Wavelengths far below the Hubble length, so A0, M, xi are constant."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, sympy as sp
t, x, y, z, e, A0, al, be = sp.symbols("t x y z e A0 alpha beta"); X = [t, x, y, z]; D = sp.diff
def Q2_orders(h, c):
    """first- and second-order parts of A_{m;n}A^{m;n}; al = dA0/dt and be = H*A0 enter only the first-order part."""
    eta = sp.diag(1, -1, -1, -1); g = eta+e*h; gi = eta-e*eta*h*eta+e**2*eta*h*eta*h*eta
    G = lambda a, b, f: sum(gi[a, d]*(D(g[d, b], X[f])+D(g[d, f], X[b])-D(g[b, f], X[d])) for d in range(4))/2
    A = [A0+e*c[0], e*c[1], e*c[2], e*c[3]]
    S = sp.Matrix(4, 4, lambda m, n: sp.expand(D(A[m], X[n])-sum(G(a, m, n)*A[a] for a in range(4))))
    S1 = S.applyfunc(lambda f: f.coeff(e, 1)); s = [1, -1, -1, -1]
    two = sum(s[m]*s[n]*S1[m, n]**2 for m in range(4) for n in range(4))
    one = 2*(al*S1[0, 0]-be*(S1[1, 1]+S1[2, 2]+S1[3, 3]))            # background A_{m;n} = diag(al,-be,-be,-be)
    return sp.expand(one), sp.expand(two)
# ---- transverse vector sector: gauge h_xz = 0
c, W = [sp.Function(n)(t, z) for n in "cW"]; h = sp.zeros(4); h[0, 1] = h[1, 0] = W
one, two = Q2_orders(h, [0, c, 0, 0]); print("vector: first order", one, "| second order", two)
xi, M2, w2, k = sp.symbols("xi M2 w2 k"); C, V = sp.symbols("C V")
L = sp.expand(-xi*(-w2*C**2+k**2*C**2-A0*k**2*C*V+A0**2*k**2*V**2/2)+M2*k**2*V**2/4)
Vs = sp.solve(D(L, V), V)[0]; print("  one field, W removed: w^2 =", sp.factor(sp.solve(sp.expand(L.subs(V, Vs)/C**2), w2)[0]), "(A0 large: k^2/2, as Rubakov-Tinyakov); kinetic sign = sign of xi")
# ---- scalar sector, Newtonian gauge: phi, psi, c0, cL
f, p, a, b = [sp.Function(n)(t, z) for n in ("f", "p", "a", "b")]
one, two = Q2_orders(sp.diag(2*f, 2*p, 2*p, 2*p), [a, 0, 0, D(b, z)])
def quad(E):                                                          # E bilinear in derivatives -> hermitian matrix in Fourier space
    F = [f, p, a, b]; w, q = sp.symbols("w q"); u = sp.symbols("u0:4"); v = sp.symbols("v0:4")
    def lin(expr, s, am):                                             # linear functional -> amplitudes
        for i in range(4):
            for nt in (2, 1, 0):
                for nz in (2, 1, 0):
                    if nt+nz: expr = expr.subs(sp.Derivative(F[i], *([t]*nt+[z]*nz)), am[i]*(s*sp.I*w)**nt*(-s*sp.I*q)**nz)
        return expr
    return lin, u, v, w, q
lin, u, v, w, q = quad(None)
# rebuild second-order part as sum of squares of the first-order gradients
h = sp.diag(2*f, 2*p, 2*p, 2*p); eta = sp.diag(1, -1, -1, -1); g = eta+e*h; cc = [a, 0, 0, D(b, z)]; s = [1, -1, -1, -1]
S1 = sp.Matrix(4, 4, lambda m, n: sp.expand(D(cc[m], X[n])-A0*(D(h[0, m], X[n])+D(h[0, n], X[m])-D(h[m, n], X[0]))/2))
form = lambda P: lin(P.doit(), 1, u)*lin(P.doit(), -1, v)
q2 = sum(s[m]*s[n]*form(S1[m, n]) for m in range(4) for n in range(4))
q1 = form(2*(al*S1[0, 0]-be*(S1[1, 1]+S1[2, 2]+S1[3, 3])))
eh = M2*(-3*w**2*u[1]*v[1]-q**2*(u[0]*v[1]+u[1]*v[0])+q**2*u[1]*v[1]); E2 = sp.symbols("E2")
LL = sp.expand(eh-xi*q2-E2/2*q1); Mx = sp.Matrix(4, 4, lambda i, j: LL.coeff(v[i]).coeff(u[j]))
print("scalar det =", sp.factor(Mx.det()))
# with al = be = Q/2 (V ~ t, H = 1/t), k = 1, u = w^2, x = xi*A0^2/M^2, r = 1 + E2*Q^2/(2 xi); r = 0 is eps = -C/Q^2
U, r = sp.symbols("u r"); P = sp.factor(sp.expand(Mx.det()).subs({al: 1, be: 1}).subs({E2: (r-1)*xi/2, q: 1}).subs(w, sp.sqrt(U)))   # Q = 2
print("scalar det (k=1):", P)
def count(xv, rv, A):
    vals = {al: 1, be: 1, E2: sp.Rational(rv-1)*xv/2, xi: xv, A0: sp.Rational(str(A)), M2: 1, q: 1}
    fn = sp.lambdify(w, Mx.subs(vals), "numpy"); pol = sp.Poly(sp.expand(sp.expand(Mx.det()).subs(vals).subs(w, sp.sqrt(U))), U); out = []
    n = lambda uu: int((np.linalg.eigvalsh(np.array(fn(np.sqrt(uu)), complex)) > 0).sum())
    for z0 in sorted({complex(v) for v in pol.nroots(n=20)}, key=lambda v: v.real):
        if abs(z0) < 1e-9: continue
        if abs(z0.imag) > 1e-9 or z0.real < 0: out.append((f"{z0.real:.3g}{z0.imag:+.3g}i", "grows")); continue
        d = 1e-4*max(z0.real, 1e-3); j = n(z0.real+d)-n(z0.real-d); out.append((round(z0.real, 5), {1: "healthy", -1: "GHOST", 0: "pair/none"}[j]))
    return out
print("scalar sector, u = (w/k)^2:")
for nm, xv, rv in (("quadratic xi=+1", 1, 1), ("quadratic xi=-1", -1, 1), ("curved r=+3", 1, 3), ("curved r=-3", 1, -3), ("eps=-C/Q^2 r=0", 1, 0), ("eps=+C/Q^2 r=0", -1, 0)):
    for A in (.1, .9, 1.2, 30): print(f"  {nm:17s} A0/M={A:4}:", count(xv, rv, A))
# ---- one field, A0 = 30 M: scan the curvature parameter r. Is anything healthy in BOTH sectors?  (transverse kinetic sign = sign of xi)
bad = [rv for rv in [sp.Rational(j, 20) for j in range(-100, 101, 20)] if all(o[1] == "healthy" for o in count(1, rv, 30))]
print("xi>0, A0=30M: values of r in [-5,5] with a healthy scalar sector:", bad, " (xi<0 always has a transverse ghost)")
