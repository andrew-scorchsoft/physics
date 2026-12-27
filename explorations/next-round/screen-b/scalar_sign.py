"""T10-01. Sign of the curvature energy for helicity 2 and helicity 0."""
import sympy as sp
k, p, h, U, g = sp.symbols("k psi h U g", positive=True)
K = sp.Matrix([0, 0, k]); I3 = sp.eye(3)
def energy(H):
    # linear Einstein tensor in momentum space (d -> i k); potential = h_ij G_ij / 2
    tr = H.trace(); kk = k**2; v = H*K; s = (K.T*H*K)[0]
    R = sp.Matrix(3, 3, lambda i, j: (kk*H[i, j] - K[i]*v[j] - K[j]*v[i] + K[i]*K[j]*tr)/2)
    Rs = R.trace(); G = R - I3*Rs/2
    assert sp.simplify(G*K) == sp.zeros(3, 1)
    return sp.simplify(sum(H[i, j]*G[i, j] for i in range(3) for j in range(3))/2), sp.simplify(Rs)
e2, _ = energy(sp.Matrix([[h, 0, 0], [0, -h, 0], [0, 0, 0]]))
e0, R0 = energy(p*(I3 - K*K.T/k**2))
print("helicity 2 potential:", e2)
print("helicity 0 potential:", e0, "  R =", R0)
print("with penalty U R^2 :", sp.factor(e0 + U*R0**2), " -> negative for k^2 <", sp.solve(e0/k**2/p**2 + U*R0**2/k**2/p**2, k**2))
# Loophole: add a U(1) field whose Gauss law is div E = R(h). Longitudinal energy g E_L^2 = g R^2/k^2
print("with div E = R, g E^2:", sp.factor(e0 + g*R0**2/k**2), " -> positive once g > 1/8" if sp.simplify((e0+g*R0**2/k**2).subs(g, sp.Rational(1,8)))==0 else "")
