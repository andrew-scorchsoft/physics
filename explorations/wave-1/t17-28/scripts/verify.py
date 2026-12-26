"""Re-run the decisive checks for T17-28. Needs numpy, scipy, sympy. About 10 seconds.

A  Count covariant matrix elements on one slice; recover the Weinberg-Witten thresholds.
A2 Explicit Weyl and Maxwell kernels pass a random-Lorentz test; a planted graviton
   pseudotensor with the right energy must fail it.
B  A gapless bulk with a normalisable edge fermion: the energy is found, slice by slice.
C  A gapless bulk where a covariant conserved tensor has a cut-off dependent total.
D  Contributions hidden at exactly parallel momenta scale as the wrong power of energy.
E  A wall that localises helicity two in a massive spin-two field needs negative mass squared.
"""
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import erfcx, erf

ok = True
def check(name, passed, info=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + name + ("  " + info if info else ""))

# ---------- A: exact integer linear algebra ----------
# Rotation generator (times i) on a 4-vector about the axis of p and p'=(E,-p).
J = sp.Matrix([[0,0,0,0],[0,0,-sp.I,0],[0,sp.I,0,0],[0,0,0,0]])
I4 = sp.eye(4)
kron = sp.kronecker_product
J2 = kron(J, I4) + kron(I4, J)
def dims(G, two_h):                       # weight needed is h - (-h) = 2h
    return G.shape[0] - (G - two_h*sp.eye(G.shape[0])).rank()
T = [dims(J2, n) for n in range(0, 7)]    # n = 2h = 0..6
V = [dims(J, n) for n in range(0, 7)]
print("covariant kernels at p' not parallel to p, for h = 0,1/2,1,3/2,2,5/2,3")
print("   T^{mu nu}:", T, "   J^mu:", V)
check("A  thresholds: T allows only |h|<=1, J only |h|<=1/2",
      all(T[:3]) and not any(T[3:]) and all(V[:2]) and not any(V[2:]))

# ---------- A2: explicit kernels, spinor form ----------
rng = np.random.default_rng(28)
s = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
s = [np.array(x, complex) for x in s]
g = np.diag([1., -1, -1, -1])
vec = lambda M: np.array([np.trace(x @ M)/2 for x in s])            # M = V^mu sigma_mu
mom = lambda l: vec(np.outer(l, l.conj())).real
def lorentz(S):
    return np.array([[np.trace(s[a] @ S @ s[b] @ S.conj().T).real/2 for b in range(4)] for a in range(4)])
def scalarT(lp, l):
    p, q = mom(l), mom(lp); return np.outer(p,q)+np.outer(q,p)-g*(p@g@q)
def weylT(lp, l):
    j = vec(np.outer(l, lp.conj())); P = mom(l)+mom(lp)
    return (np.outer(j,P)+np.outer(P,j))/2
def maxwellT(lp, l):
    j = vec(np.outer(l, lp.conj())); return 2*np.outer(j, j)
ref = np.array([0.3, 1.1-0.4j])
def pol(l):
    return vec(np.outer(l, ref.conj()))*np.sqrt(2)/np.conj(l[0]*ref[1]-l[1]*ref[0])
def plantedT(lp, l):                                                  # graviton pseudotensor
    return scalarT(lp, l)*(pol(lp).conj() @ g @ pol(l))**2
def defect(K):
    worst = 0
    for _ in range(20):
        l, lp = rng.normal(size=(2,2)) + 1j*rng.normal(size=(2,2))
        A = 0.4*(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))); A -= np.trace(A)/2*np.eye(2)
        S = expm(A); L = lorentz(S)
        a = K(S@lp, S@l); b = L @ K(lp, l) @ L.T
        worst = max(worst, np.abs(a-b).max()/np.abs(b).max())
    return worst
def div(K):
    l, lp = rng.normal(size=(2,2)) + 1j*rng.normal(size=(2,2))
    M = K(lp, l); q = mom(lp)-mom(l); return np.abs((g@q)@M).max()/np.abs(M).max()
def forward(K):
    l = rng.normal(size=2)+1j*rng.normal(size=2); p = mom(l)
    return np.abs(K(l,l)-2*np.outer(p,p)).max()/np.abs(np.outer(p,p)).max()
for name, K in [("scalar", scalarT), ("Weyl h=1/2", weylT), ("Maxwell h=1", maxwellT)]:
    check(f"A2 {name}: covariant, conserved, energy 2p p", max(defect(K), div(K), forward(K)) < 1e-9)
d, f = defect(plantedT), forward(plantedT)
check("A2 planted graviton pseudotensor is caught", d > 0.1 and f < 1e-9, f"covariance defect {d:.2g}, energy still right")

# ---------- B: gapless bulk, normalisable edge fermion ----------
z = sp.symbols('z', real=True)
a = sp.symbols('a', positive=True)
psi = (1+z**2)**(-a/2); m = a*z/(1+z**2)
check("B  zero mode solves psi' = -m psi, and m -> 0 far away (no gap)",
      sp.simplify(sp.diff(psi, z)+m*psi) == 0 and sp.limit(m.subs(a,1), z, sp.oo) == 0)
frac = lambda L: quad(lambda x: 2*np.exp(-x*x/(2*L*L))/(np.pi*(1+x*x)), 0, np.inf, limit=400)[0]
F = [frac(L) for L in (10, 100, 1000)]
check("B  a=1: share of energy found within depth L tends to 1", abs(F[-1]-1) < 1e-3, "L=10,100,1000: "+", ".join(f"{x:.4f}" for x in F))

# ---------- C: the convergence trap ----------
# Massless edge scalar sourcing a massless bulk scalar Phi; T' = T + v(d d - eta box)Phi.
# Extra energy, in units of g v x f(0): S = -1 - int d^3q/(2pi)^3 fhat(q) q_par^2 A(q_perp, r),
# A = int dz exp(-z^2/2r^2) exp(-k|z|)/(2k), Gaussian cut-offs, r = L/R. The q_par integral is 1.
A = lambda k, r: r*np.sqrt(np.pi/2)*erfcx(k*r/np.sqrt(2))/k
S = lambda r: -1 - sum(quad(lambda k: k*np.exp(-k*k/2)*A(k, r), lo, hi, limit=400)[0]
                       for lo, hi in [(0, 1/r), (1/r, 1), (1, 40)])
v = [S(r) for r in (10, 100, 1000, 10000)]
sl = np.diff(v)/np.log(10)
check("C  extra 'energy' depends on L/R and runs off as -log(L/R)", abs(sl[-1]+1) < 0.01,
      "values "+", ".join(f"{x:.2f}" for x in v)+f"; slope {sl[-1]:.4f}")

# ---------- D: collinear-only kernel K^00 = (E'-E)^2 delta^2(p'_perp) ----------
# Fourier transforms along a line of two different spherical cut-offs f(r), f(0)=1.
def line_hat(plane):                      # int e^{-ius} P(s) ds for even plane integral P
    return lambda u: 2*quad(lambda x: plane(x)*np.cos(u*x), 0, 12, limit=400)[0]
cut1 = line_hat(lambda x: 2*np.pi*np.exp(-x*x/2))                       # f = exp(-r^2/2)
cut2 = line_hat(lambda x: np.pi*np.sqrt(np.pi)/2*(1-erf(x*x)))          # f = exp(-r^4)
def level(E, R, fh):
    u = np.linspace(-14, 14, 561)
    y = np.array([w*w*fh(abs(w))/(2*(E+w/R)) for w in u])
    return np.trapezoid(y, u)/(2*np.pi)**3
e = {(k, E): level(E, 200, fh) for k, fh in (("gauss", cut1), ("quartic", cut2)) for E in (1., 2.)}
ratios = [e[k, 2.]/e[k, 1.] for k in ("gauss", "quartic")]
check("D  finite total 1/(4 pi E), not E, for both cut-offs",
      all(abs(e[k, E]*4*np.pi*E-1) < 0.01 for k, E in e), f"E=2 over E=1: {ratios[0]:.3f}, {ratios[1]:.3f} (energy needs 2)")

# ---------- E: massive 5D spin two on a wall ----------
prof = sp.sech(z); m2 = sp.simplify(sp.diff(prof, z, 2)/prof)
tot = quad(sp.lambdify(z, sp.diff(prof,z)**2 + m2*prof**2, ['numpy', {'sech': lambda x: 1/np.cosh(x)}]), -30, 30)[0]
check("E  zero mode sech z needs m^2 = 1 - 2 sech^2 z, negative at the wall",
      m2.subs(z, 0) == -1 and abs(tot) < 1e-9, "int(psi'^2 + m^2 psi^2) = 0")

print("\nALL PASS" if ok else "\nSOMETHING FAILED")
raise SystemExit(0 if ok else 1)
