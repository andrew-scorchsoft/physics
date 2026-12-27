"""Quantum graviton (attracts, couples to mass) plus a quantum massless vector (repels, couples to baryon
number B) tuned to cancel the pull between two gold balls. What entangling pull is left for others?
B/M in units where B/M = B / (atomic mass in u). Isotope masses in u (AME values, rounded)."""
import sympy as sp
u={'Be9':(9,9.012183),'Al27':(27,26.981538),'Si28':(28,27.976927),'Fe56':(56,55.934936),'Pt195':(195,194.964792),'Au197':(197,196.966570)}
b={n:B/m for n,(B,m) in u.items()}; q2=1/b['Au197']**2
print("share of the Newtonian pull still entangling, 1 - q^2 (B/M)_A (B/M)_B")
for a in b: print(f"{a:6s}", " ".join(f"{1-q2*b[a]*b[c]:+.1e}" for c in b))
# Signs of static exchange per unit T00*T00, by spin (attraction positive), tree level.
rho=sp.Symbol('rho'); print("massless spin 2: 1-1/2 =",sp.Rational(1,2),"; massive spin 2: 1-1/3 =",sp.Rational(2,3),"; spin 0: +; spin 1 (own current): -")
