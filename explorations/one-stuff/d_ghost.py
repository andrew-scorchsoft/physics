#!/usr/bin/env python3
"""D263 route D. Self-tuning by growing vector fields, L = eps(Q_1..Q_N) + Einstein, Q_n^2 = A_{m;v}A^{m;v}
(Emelyanov & Klinkhamer 1107.0961; Santillan & Scornavacche 1705.04897). Transverse-vector sector, short wavelengths."""
import sympy as sp
t, z, e, A0, xi, M2 = sp.symbols("t z e A0 xi M2"); x, y = sp.symbols("x y"); X = [t, x, y, z]
c, V, s = [sp.Function(n)(t, z) for n in ("c", "V", "s")]          # delta A_x, h_0x, and h_xz-type mode set to zero by gauge
g = sp.diag(1, -1, -1, -1); g[0, 1] = g[1, 0] = e*V
gi = g.inv(); D = sp.diff
G = [[[sum(gi[a, d]*(D(g[d, b], X[f])+D(g[d, f], X[b])-D(g[b, f], X[d])) for d in range(4))/2 for f in range(4)] for b in range(4)] for a in range(4)]
A = [A0, e*c, 0, 0]
dA = sp.Matrix(4, 4, lambda m, n: D(A[m], X[n])-sum(G[a][m][n]*A[a] for a in range(4)))
Q2 = sum(gi[m, a]*gi[n, b]*dA[m, n]*dA[a, b] for m in range(4) for n in range(4) for a in range(4) for b in range(4))
ser = [sp.simplify(sp.diff(Q2, e, k).subs(e, 0)/sp.factorial(k)) for k in (0, 1, 2)]
print("Q^2 order by order (A0 slowly varying):", ser)
ct, cz, Vz, Vt = D(c, t), D(c, z), D(V, z), D(V, t)
q = sp.expand(ser[2]); print("time-kinetic coefficient of c:", q.coeff(ct, 2), "  of V:", q.coeff(Vt, 2))
C, W, k = sp.symbols("C W k"); L = k**2*(C**2-A0*C*W+A0**2*W**2/2)
assert sp.simplify(q-(-ct**2+cz**2-A0*cz*Vz+A0**2*Vz**2/2)) == 0
print("static: c =", sp.solve(sp.diff(L, C), C)[0], " leaves", sp.factor(L.subs(C, sp.solve(sp.diff(L, C), C)[0])), "* xi, so frame dragging shifts by the same sum xi_n A_n^2 as Newton's law")
