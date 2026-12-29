#!/usr/bin/env python3
"""D259 Track D. Equilibrium media and the sign of the mass-current response.
1 random finite quantum media obey the spin-flip inequality; 2 the constraint
energy of linearised GR gives the PPN coefficient -4 (opposite sign);
3 a lattice Proca field shows the local-contact loophole and its range;
4 Lorentz-invariant tensor exchange; 5 constant-D disformal terms are pure gauge."""
import numpy as np, sympy as sp
from scipy.linalg import expm

print("1. Spin flip in random Gibbs states: J.(<O>_+ - <O>_-) >= 0")
rng = np.random.default_rng(259)
def herm(n):
    a = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); return (a+a.conj().T)/2
worst = np.inf
for _ in range(400):
    n = int(rng.integers(3, 12)); H, O00 = herm(n), herm(n)
    O = [herm(n) for _ in range(3)]; J = rng.normal(size=3)*rng.uniform(.01, 3)
    beta = 10**rng.uniform(-1, 1.5); JO = sum(j*o for j, o in zip(J, O))
    def mean(s):
        w, U = np.linalg.eigh(H-O00-s*JO); p = np.exp(-beta*(w-w[0])); p /= p.sum()
        return float(np.real(np.einsum('i,ji,jk,ki', p, U.conj(), JO, U)))
    worst = min(worst, mean(1)-mean(-1))
print(f"   400 media, smallest value {worst:.3e} (never negative)"); assert worst >= -1e-10

print("2. Momentum-constraint energy of linearised GR for transverse current J")
G, k, j = sp.symbols('G k j', positive=True)
kv = sp.Matrix([0, 0, k]); Jv = sp.Matrix([j, 0, 0])
pi = sp.Matrix(3, 3, lambda a, b: sp.I*(kv[a]*Jv[b]+kv[b]*Jv[a])/(2*k**2))
assert sp.simplify(sp.I*pi*kv + Jv/2) == sp.zeros(3, 1)      # d_j pi^ij = -J_i/2
E = sp.simplify(16*sp.pi*G*(sum(pi[a, b]*sp.conjugate(pi[a, b]) for a in range(3) for b in range(3))
                            - sp.Abs(pi.trace())**2/2))
# static energy = -(1/2) J_i h_0i with h_0i = c * 4 pi G J_i/k^2  (c = -(4g+4+a1)/2)
c = sp.solve(sp.Eq(-sp.Rational(1, 2)*sp.Symbol('c')*4*sp.pi*G*j**2/k**2, E), sp.Symbol('c'))[0]
print("   energy =", E, "  => h_0i coefficient c =", c, "=> 4g+4+a1 =", -2*c); assert c == -4

print("3. Lattice Proca field (local contact rho^2/2m^2): energy of unit wave of charge")
for m in (1e-1, 1e-2):
    for kk in (1., 1e-1, 1e-2, 1e-3):
        contact = 1/(2*m**2); exchange = -(kk**2/m**2)/(2*(kk**2+m**2))
        # independent check: minimise the two-variable quadratic Hamiltonian numerically
        # H = E_L^2/2 + (rho - i k E_L)^2/(2 m^2) + m^2 A_L^2/2, charge rho = 1 (real form)
        e = kk/m**2/(1+kk**2/m**2); num = e*e/2 + (1-kk*e)**2/(2*m**2)
        assert abs(num-(contact+exchange)) < 1e-9*contact
        print(f"   m={m:g} k={kk:g}: E={num:.6g}, 1/2(k^2+m^2)={1/(2*(kk**2+m**2)):.6g}, k^2 E={kk**2*num:.3g}")
print("   repulsion with 1/k^2 form only for k>>m; k^2 E -> 0 as k -> 0: a finite-range effect")

print("4. Exchange (T.T - a T^2)/k^2: rest-frame potentials")
a, U, v = sp.symbols('a U v')
eta = sp.diag(-1, 1, 1, 1); u = sp.Matrix([1, v, 0, 0]); T = u*u.T          # T^{mu nu}, rho=1
Tl = eta*T*eta; tr = sp.expand((eta*T).trace()); h = Tl - a*eta*tr
nrm = 2*U/h[0, 0].subs(v, 0); h = (h*nrm)
gam = sp.simplify(h[1, 1].subs(v, 0)/(2*U)); g0 = sp.simplify(sp.diff(h[0, 1], v).subs(v, 0)/U)
print("   gamma =", gam, " h_0i/(U v_i) =", g0, " 4(1+gamma)+alpha1 =", sp.simplify(-2*g0),
      " alpha1 =", sp.simplify(-2*g0-4*(1+gam)))
for val in (0, sp.Rational(1, 3), sp.Rational(1, 2)): print("   a =", val, "gamma =", gam.subs(a, val))

print("5. Linear disformal terms about a constant background gradient b_mu")
X = sp.symbols('t x y z'); s = sp.Function('s')(*X); b = sp.symbols('b0:4'); D, D1 = sp.symbols('D D1')
def riem(H):
    d = lambda f, i, q: sp.diff(f, X[i], X[q])
    return [sp.simplify(sp.expand(d(H[i, n], m, r)+d(H[m, r], n, i)-d(H[m, i], n, r)-d(H[n, r], m, i)))
            for m in range(4) for n in range(m) for r in range(4) for i in range(r)]
Hd = sp.Matrix(4, 4, lambda i, q: D*(b[i]*sp.diff(s, X[q])+b[q]*sp.diff(s, X[i])))
Hp = sp.Matrix(4, 4, lambda i, q: D1*s*b[i]*b[q])
print("   constant D: linear Riemann all zero:", all(x == 0 for x in riem(Hd)))
print("   D'(phi) phi b b: linear Riemann all zero:", all(x == 0 for x in riem(Hp)))

print("6. How much of gravity could an equilibrium medium supply? (Einstein tensor + medium share e)")
g_lo = 2.1e-5-2*2.3e-5                            # Cassini, two sigma low end of gamma-1
for lab, a_lo in (("pulsar J1738+0333, 95%", -0.4e-5-3.1e-5), ("lunar laser ranging", -1e-4)):
    bend, conf = -a_lo/4, -g_lo                   # e(1+gm) <= -a1/4 ; e(1-gm) = 1-gamma
    print(f"   {lab}: e(1+gm) <= {bend:.2e}, e(1-gm) <= {conf:.2e}, so e <= {(bend+conf)/2:.1e} for any gm")
