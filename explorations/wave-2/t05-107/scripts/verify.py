"""Checks for T05-107. One to two minutes: python scripts/verify.py

Signature (-,+,+,+). p^2 > 0 is spacelike. These are spot checks: the proofs are in PROOF.md.
"""
import itertools
import numpy as np
import sympy as sp
from sprinkle import ETA, L, Source, lorentz, ring, s0, shell, weyl_wave

ok = True
rng = np.random.default_rng(20261226)


def check(name, passed, note=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + name + ("  [" + note + "]" if note else ""))


# ---------- 0. Tools ----------
print("0. Tools")
src = ring(tau=1.5)
Lam = lorentz(rng, np.array([1.0]))
a0 = np.array([0.7, -0.4, 0.9, 0.3])
fast = src.f(src.setup(Lam), a0[None, None, :])[0, 0]
# the ring straight from its definition in wave 1, by symbolic derivatives and a 4D grid
t, x, y, z = X = sp.symbols("t x y z", real=True)
chi, Phi = sp.exp(-t**2/(2*sp.Rational(9, 4))), sp.exp(-(x**2 + y**2 + z**2)/2)
V = [sp.diff(Phi, y), -sp.diff(Phi, x), sp.Integer(0)]
b = sp.zeros(4)
for i in range(3):
    b[0, i+1] = b[i+1, 0] = chi*sum(sp.diff(V[i], v, 2) for v in (x, y, z))
    for j in range(3):
        b[i+1, j+1] = -sp.diff(chi, t)*(sp.diff(V[i], X[j+1]) + sp.diff(V[j], X[i+1]))
check("the ring is conserved and traceless (exact)",
      all(sp.simplify(sum(sp.diff(b[m, n], X[m]) for m in range(4))) == 0 for n in range(4))
      and sp.simplify(-b[0, 0] + b[1, 1] + b[2, 2] + b[3, 3]) == 0)
gt, gs = np.linspace(-9, 9, 41), np.linspace(-6, 6, 41)
G = np.meshgrid(gt, gs, gs, gs, indexing="ij")
li = np.linalg.inv(Lam[0])
S = li.T @ s0 @ li
d = np.stack([G[k] - a0[k] for k in range(4)], -1) @ li.T
psi = np.exp(-0.5*np.sum(d*d, -1)/L**2)
dens = sp.lambdify(X, sum(b[m, n]*sp.Float(S[m, n]) for m in range(4) for n in range(4)), "numpy")
slow = np.sum(dens(*G)*psi)*(gt[1]-gt[0])*(gs[1]-gs[0])**3
check("jump amplitude: closed form against a 4D grid", abs(slow/fast - 1) < 1e-6, f"{fast:.6f}, {slow:.6f}")

# Campbell's theorem for shot noise: E exp(i sum f) = exp(-rate x integral of (1 - e^{if}))
box, dens_, Y, runs = 11.0, 6e-5, 1.0, 3000
etas = np.linspace(0, Y, 41)
shape = np.sinh(etas)**2
cdf = np.concatenate([[0], np.cumsum((shape[1:] + shape[:-1])/2)])
groupvol = 4*np.pi*(np.sinh(2*Y)/4 - Y/2)
mean = dens_*groupvol*(2*box)**4
num = rng.poisson(mean, runs)
e = np.interp(rng.random(num.sum())*cdf[-1], cdf, etas)
pts = rng.uniform(-box, box, (num.sum(), 1, 4))
fs = np.concatenate([src.f(src.setup(lorentz(rng, ee)), pp)[:, 0]
                     for ee, pp in zip(np.array_split(e, 40), np.array_split(pts, 40))])
phase = np.add.reduceat(np.append(fs, 0), np.minimum(np.cumsum(num) - num, len(fs)))
sim, err = np.cos(phase).mean(), np.cos(phase).std()/np.sqrt(runs)
bounded = {"b": lambda f: 2*np.sin(f/2)**2}
grid = np.linspace(0.05, Y, 12)
vals = np.array([0] + [shell(src, g_, bounded, rng)["b"][0] for g_ in grid])
Gam = dens_*np.trapezoid(vals, np.append(0, grid))
check("Campbell's shot-noise theorem reproduced by direct simulation", abs(sim - np.exp(-Gam)) < 4*err + 0.01,
      f"simulated {sim:.3f} +- {err:.3f}, formula {np.exp(-Gam):.3f}")

# ---------- 1. Fixed momentum (Theorem 1) ----------
print("\n1. One spacelike momentum")
# exact: a boost has no common fixed vector with its rotations on the spin-2 part
def gens(metric):
    g = sp.diag(*metric)
    out = []
    for i, j in itertools.combinations(range(3), 2):
        A = sp.zeros(3); A[i, j], A[j, i] = 1, -1
        out.append(g.inv()*A)
    return out
idx = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
def sym2(M, group=False):
    out = sp.zeros(6)
    for c, (i, j) in enumerate(idx):
        T = sp.zeros(3); T[i, j] = T[j, i] = 1
        D = M*T*M.T if group else M*T + T*M.T
        for r, (p, q) in enumerate(idx):
            out[r, c] = D[p, q]
    return out
B = sym2(gens((-1, 1, 1))[0])
check("boost weights on conserved tensors are 0, 0, +-1, +-2 (exact)",
      sorted(B.eigenvals(multiple=True)) == [-2, -1, 0, 0, 1, 2])
fixed = sp.Matrix.vstack(*[sym2(M) for M in gens((-1, 1, 1))]).nullspace()
check("the only vector fixed by all boosts is the trace part (exact; Bednorz and Belzig's result)",
      len(fixed) == 1 and fixed[0]/fixed[0][3] == sp.Matrix([-1, 0, 0, 1, 0, 1]))

def rate_above(v, s, Ymax, compact=False, n=4000):
    """Invariant measure of {h : |h v| > s}, h = R(a) boost(e) R(b), rapidity below Ymax."""
    e = np.linspace(0, Ymax, 1200); a, c = rng.uniform(0, 2*np.pi, (2, 300))
    tot = np.zeros_like(e)
    for th, ph in zip(a, c):
        def R(u): return np.array([[1, 0, 0], [0, np.cos(u), -np.sin(u)], [0, np.sin(u), np.cos(u)]])
        w = R(ph) @ v @ R(ph).T
        for k, ee in enumerate(e[::20]):
            Bm = np.array([[np.cosh(ee), np.sinh(ee), 0], [np.sinh(ee), np.cosh(ee), 0], [0, 0, 1]])
            if compact:
                Bm = np.array([[np.cos(ee), -np.sin(ee), 0], [np.sin(ee), np.cos(ee), 0], [0, 0, 1]])
            tot[k*20:(k+1)*20] += np.linalg.norm(Bm @ w @ Bm.T) > s
    dens = np.abs(np.sin(e)) if compact else np.sinh(e)
    return 2*np.pi*np.trapezoid(tot/300*dens, e)
nulls = np.array([1.0, 0.6, 0.8]); cone = np.outer(nulls, nulls)            # lightest orbit: null squared
shear = np.array([[0, 0, 0], [0, 0, 1.0], [0, 1.0, 0]])
for lab, v in (("null-squared tensor", cone), ("shear", shear)):
    r = [rate_above(v, 0.5, Ym) for Ym in (2, 4, 6)]
    check(f"jumps from the {lab} orbit: rate above a fixed size grows without limit", r[2] > 5*r[1] > 25*r[0]/2,
          "rapidity cut 2, 4, 6: " + ", ".join(f"{q:.3g}" for q in r))
r = rate_above(shear, 0.5, np.pi, compact=True)
check("plant: with rotations only, the same count is finite", 0 < r < 4*np.pi*2 + 1, f"{r:.3g}")

# ---------- 2. Finite mean is enough (Theorem 2) ----------
print("\n2. Decoherence faster than linear in a weak source")
p0, p1, p2, p3, dl = sp.symbols("p0 p1 p2 p3 delta", positive=True)
g4 = sp.diag(-1, 1, 1, 1)
def Etensor(n, p):
    """Conserved, traceless tensor built from a null n and a momentum p (upper indices)."""
    pp = (p.T*g4*p)[0]; nT = n - p*(n.T*g4*p)[0]/pp
    Pi = g4 - p*p.T/pp
    return nT*nT.T - Pi*(nT.T*g4*nT)[0]/3
n0, p = sp.Matrix([1, 1, 0, 0]), sp.Matrix([p0, p1, p2, p3])
E0 = Etensor(n0, p)
check("E is conserved and traceless (exact)",
      sp.simplify(E0*g4*p) == sp.zeros(4, 1) and sp.simplify((g4*E0).trace()) == 0)
c, s = (dl + 1/dl)/2, (dl - 1/dl)/2
Bst = sp.Matrix([[c, s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
check("a boost that shrinks n by delta shrinks E by delta squared (exact)",
      sp.simplify(Bst*E0*Bst.T - dl**2*Etensor(n0, Bst*p)) == sp.zeros(4))
P0 = sp.Matrix([0, 0, 0, 1])
rows = [list(Etensor(sp.Matrix([5, 5*cc, 5*ss, 0]), P0)) for cc, ss in
        ((1, 0), (0, 1), (-1, 0), (0, -1), (sp.Rational(3, 5), sp.Rational(4, 5)))]
check("five null directions give the whole spin-2 part (exact)", sp.Matrix(rows).rank() == 5)

def multiplier_norm(delta, N=512, W=24.0):
    """L1 norm of the kernel whose transform is rho(s(p)/delta) chi(p), in the two stretched directions."""
    u = np.linspace(-W, W, N, endpoint=False)
    bump = lambda q: np.where(np.abs(q) < 1, np.exp(-1/np.maximum(1 - q*q, 1e-12)), 0)
    U, W2 = np.meshgrid(u, u, indexing="ij")          # U = (p.n)/delta, W2 = other light-cone momentum
    s_ = U*(1 + 0.3*np.sin(delta*U) + 0.2*W2)         # curved family: s(p) = (p.n) w(p)
    F = bump(s_/1.5)*bump(W2/2)*bump(delta*U/3)
    k = np.abs(np.fft.ifft2(F))
    return k.sum()
nm = [multiplier_norm(q) for q in (0.3, 0.1, 0.03, 0.001)]
check("slab cut-offs cost a bounded factor, however thin the slab", max(nm)/min(nm) < 1.2,
      ", ".join(f"{q:.3f}" for q in nm))
# for currents the same trick fails: this seminorm is invariant, finite and not zero
J = lambda X4: np.stack([X4[..., 1]*0, -X4[..., 2], X4[..., 1], X4[..., 1]*0], -1) * \
    np.exp(-0.5*np.sum(X4**2, -1))[..., None]          # a compact, conserved ring current
lam = np.linspace(-30, 30, 60001)
def line(current, x0, k):
    pts = x0 + lam[:, None]*k
    return np.trapezoid(current(pts) @ ETA @ k, lam)
k, x0 = np.array([1.0, 0, 1.0, 0]), np.array([0.2, 0.9, 0.1, 0.3])
Lm = lorentz(rng, np.array([1.2]))[0]; Li = np.linalg.inv(Lm)
v1 = line(J, x0, k)
v2 = line(lambda q: J(q @ Li.T) @ Lm.T, Lm @ x0, Lm @ k)
v3 = line(J, x0, 2.7*k)
check("for currents, sums along light rays are boost invariant, finite and non-zero (so Theorem 2 needs spin 2)",
      abs(v1) > 0.1 and abs(v2/v1 - 1) < 1e-6 and abs(v3/v1 - 1) < 1e-6, f"{v1:.5f}, {v2:.5f}, {v3:.5f}")

# ---------- 3. Sprinkled jumps on the spinning ring (Theorem 3 and kill test K2) ----------
print("\n3. Sprinkled jumps: decoherence rate per unit rapidity")
laws = {"every jump the same size": lambda f: 2*np.sin(f/2)**2,
        "stable law, index 1.5": lambda f: np.abs(f)**1.5,
        "stable law, index 1": lambda f: np.abs(f),
        "stable law, index 0.2": lambda f: np.abs(f)**0.2}
cuts = np.arange(0.25, 6.01, 0.25)
def table(s_, spread=1.3):
    out = {k_: [] for k_ in laws}
    for e_ in cuts:
        r_ = shell(s_, e_, laws, rng, n=300, m=300, spread=spread)
        for k_ in laws:
            out[k_].append(r_[k_][0])
    return {k_: np.array(v_) for k_, v_ in out.items()}
T_ring, T_space = table(ring()), table(weyl_wave((0, 0, 0, 3.0), 4.0))
T_time = table(weyl_wave((3.0, 0, 0, 0), 12.0))
for k_ in laws:
    for lab, T in (("spinning ring", T_ring), ("spacelike spin-2 wave packet", T_space)):
        slope = np.log(T[k_][-1]/T[k_][-9])/2
        want = 3 + {"stable law, index 1.5": 1.5, "stable law, index 1": 1, "stable law, index 0.2": 0.2}.get(k_, 0)
        check(f"{lab}, {k_}: no levelling off", abs(slope - want) < 0.6,
              f"rate grows as exp({slope:.2f} x rapidity), hand estimate {want:g}")
    tot = np.cumsum(T_time[k_])
    check(f"plant 1, timelike source, {k_}: levels off", tot[-1]/tot[11] - 1 < 1e-3 and tot[-1] > 0,
          f"share added beyond rapidity 3: {tot[-1]/tot[11] - 1:.1e}")

def frameless(N, W):
    """Plant 2: jumps with no frame, felt through the trace. phi-hat = exp(-(p^2)^2/4)."""
    r = np.linspace(W/N, W, N); tt = np.linspace(-W, W, 2*N + 1)
    om, q = np.linspace(-8, 8, 321), np.linspace(1e-6, 8, 160)
    O, Q = np.meshgrid(om, q, indexing="ij")
    F = np.exp(-(O**2 + Q**2)/2)*np.exp(-(Q**2 - O**2)**2/4)*Q
    amp = np.cos(np.outer(tt, om)) @ F @ np.sin(np.outer(q, r))/r*(om[1]-om[0])*(q[1]-q[0])
    return np.sum((1 - np.cos(3*amp))*4*np.pi*r**2)*(r[1]-r[0])*(tt[1]-tt[0])
f1, f2 = frameless(120, 12.0), frameless(240, 24.0)
check("plant 2, frameless trace jumps: finite and not zero", f1 > 1 and abs(f2/f1 - 1) < 1e-2, f"{f1:.4g}, {f2:.4g}")

# ---------- 4. Straight defects: bookkeeping in the proof of Theorem 3 ----------
print("\n4. Lines, sheets and walls")
def minors(M):
    d_ = M.shape[1]
    return np.array([np.linalg.det(M[list(rr)]) for rr in itertools.combinations(range(4), d_)])
worst = 0.0
for d_ in (1, 2, 3, 4):
    for trial in range(60):
        D = np.linalg.qr(np.column_stack([[0, 0, 0, 1.0], rng.normal(size=(4, 3))])[:, :d_])[0]
        eta = np.array([9.0, 12.0])
        grow = []
        for ee in eta:
            Bm = np.eye(4); Bm[0, 0] = Bm[1, 1] = np.cosh(ee); Bm[0, 1] = Bm[1, 0] = np.sinh(ee)
            grow.append(np.linalg.norm(minors(Bm @ D)))
        lam_ = np.log(grow[1]/grow[0])/3
        worst = max(worst, abs(lam_ - (d_ in (2, 3))))   # sheets and lines stretch, points and walls don't
check("a boost fixing p stretches the momentum plane by a constant or by exp(rapidity), for generic planes",
      worst < 0.02, f"largest error in the exponent {worst:.1e}")
Dn = np.column_stack([[0, 0, 0, 1.0], [1, -1, 0, 0]])
Bm = np.eye(4); Bm[0, 0] = Bm[1, 1] = np.cosh(5); Bm[0, 1] = Bm[1, 0] = np.sinh(5)
check("plant: the one null direction the proof must avoid does shrink",
      np.linalg.norm(minors(Bm @ Dn))/np.linalg.norm(minors(Dn)) < 0.01)

# ---------- 5. A randomly boosted integer lattice (kill test K3) ----------
print("\n5. A true invariant law that isn't sprinkled")
# integer symmetries of t^2 - x^2 - y^2, extended by z: they fix the lattice momentum (0; 0, 0, 1)
Ms = [sp.Matrix([[3, 2, 2], [2, 2, 1], [2, 1, 2]]), sp.Matrix([[3, -2, 2], [-2, 2, -1], [2, -1, 2]]),
      sp.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])]
met = sp.diag(-1, 1, 1)
good = all(M.T*met*M == met and M.det() == 1 for M in Ms)
fix = sp.Matrix.vstack(*[sym2(M, True) - sp.eye(6) for M in Ms]).nullspace()
check("only the trace part survives the lattice's own symmetries (exact)",
      good and len(fix) == 1 and fix[0]/fix[0][3] == sp.Matrix([-1, 0, 0, 1, 0, 1]))

print("\n" + ("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"))
raise SystemExit(0 if ok else 1)
