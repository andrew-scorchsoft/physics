"""D263 route G: exact checks behind G-RELATIVISTIC.md, sections 1 and 2.
1. x, gamma, dragging and radiation shares from the exchange amplitude.
2. A covariant symmetric tensor cannot create a massless helicity +-2 state.
3. The 1/mu^4 weight in the Wightman function and the resulting ceiling on the tail.
"""
import sympy as sp
import mpmath as mp

eta = sp.diag(-1, 1, 1, 1)
g, r2, r0 = sp.symbols('rho_g rho_2 rho_0', nonnegative=True)
low = lambda T: eta * T * eta
con = lambda A, B: sp.expand(sum(low(A)[i, j] * B[i, j] for i in range(4) for j in range(4)))
tr = lambda A: sp.expand(sum(eta[i, i] * A[i, i] for i in range(4)))
def amp(A, B):
    c, t = con(A, B), tr(A) * tr(B)
    return sp.expand(g * (c - t / 2) + r2 * (c - t / 3) + r0 * t)

print("== 1. exchange between conserved sources ==")
M = sp.zeros(4); M[0, 0] = 1                       # unit mass at rest
L = sp.zeros(4); L[0, 0] = L[3, 3] = L[0, 3] = L[3, 0] = 1    # light ray, unit energy
N = amp(M, M); X = amp(M, L)
print("mass-mass  :", N, "   mass-light :", X)
x = sp.simplify(X / N / 2)                          # GR: X/N = 2
G = N
fg, f2, f0 = g / 2 / G, sp.Rational(2, 3) * r2 / G, r0 / G      # shares of the static force
print("x - (f_g + 3/4 f_2) =", sp.simplify(x - (fg + sp.Rational(3, 4) * f2)))
print("(1-gamma) - (f_2/2 + 2 f_0) =", sp.simplify((2 - 2 * x) - (f2 / 2 + 2 * f0)))
J1 = sp.zeros(4); J1[0, 1] = J1[1, 0] = 1
print("current-current:", amp(J1, J1), " (GR sign when negative); dragging mu - x =",
      sp.simplify(-amp(J1, J1) / (4 * N) - x))

print("== radiation, circular orbit (traceless oscillating quadrupole) ==")
# angular averages: <|nS|^2>=1/3, <(nSn)^2>=2/15 for |S|^2=1
TT = 1 - 2 * sp.Rational(1, 3) + sp.Rational(2, 15); T2 = sp.Rational(2, 15)
flux = g * (TT - T2 / 2) + r2 * (TT - T2 / 3) + r0 * T2
ratio = sp.simplify(flux / G / (2 * (TT - T2 / 2)))
print("flux/GR - (f_g + 19/24 f_2 + 1/6 f_0) =",
      sp.simplify(ratio - (fg + sp.Rational(19, 24) * f2 + f0 / 6)), "; FP at equal coupling:",
      (TT - T2 / 3) / (TT - T2 / 2))

print("== 2. null rotations acting on <0|O_mn|k, helicity> ==")
a, b = sp.symbols('a b', real=True); z = (a**2 + b**2) / 2
# little-group element fixing k=(1,0,0,1), order (t,x,y,z)
W = sp.Matrix([[1 + z, a, b, -z], [a, 1, 0, -a], [b, 0, 1, -b], [z, a, b, 1 - z]])
assert sp.simplify(W.T * eta * W - eta) == sp.zeros(4)
v = sp.symbols('s0:10'); S = sp.zeros(4); k = 0
for i in range(4):
    for j in range(i, 4):
        S[i, j] = S[j, i] = v[k]; k += 1
D = (W * S * W.T - S).applyfunc(sp.expand)
eqs = [c for e in D for c in sp.Poly(e, a, b).coeffs()]
print("invariant tensors:", sp.solve(eqs, v, dict=True), "-> k k and eta only (helicity 0)")

print("== 3. weight of rho_2 in the vacuum correlator of O_00, and the tail ==")
E, p, m = sp.symbols('E p m', positive=True)
P = sp.simplify(sp.Rational(2, 3) * (-1 + E**2 / m**2)**2).subs(E, sp.sqrt(p**2 + m**2))
print("P2(00,00) =", sp.simplify(P), " so int dmu^2 rho_2/mu^4 must converge at 0")
mp.mp.dps = 20
for q in (2, 3, 4):      # rho_2 ~ mu^q, allowed only for q > 2 (dmu^2 mu^q/mu^4)
    F = lambda R: mp.quad(lambda u: 2 * u * u**q * mp.exp(-u * R), [0, 1 / R, 10 / R, 60 / R]) / R
    s = mp.log(F(1e4) / F(1e3)) / mp.log(10)
    print(f"rho_2 ~ mu^{q}: V ~ r^{mp.nstr(s, 6)}", "(limit case, excluded)" if q == 2 else "")
