"""Second referee's own checks on PROOF.md (the nine items nobody had read).
Run: python check2.py   (about a minute on one core; needs numpy, sympy, mpmath). No code is shared with
scripts/, blind/ or referee-code/."""
import itertools
import mpmath as mp
import numpy as np
import sympy as sp

ALL = True


def report(name, ok, info=""):
    global ALL
    ALL &= bool(ok)
    print(("ok    " if ok else "FAIL  ") + name + (f"   [{info}]" if info != "" else ""))


# ---------------------------------------------------------------- item 1: one ray, explicit constant
# 1-|z| = 2/(e^r+1) lies in [e^-r, 2e^-r), so P >= e^r/9 on the arc of half-width e^-r and
# E >= (1/27) e^{3r/2} mu(arc), for every r >= 0 and every measure.
rng = np.random.default_rng(5)


def field(ang, wt, th, r):
    rho = np.tanh(r / 2)
    om = 2 / (np.exp(r) + 1)                                  # 1 - rho, without cancellation
    pk = om * (1 + rho) / (om**2 + 4 * rho * np.sin((ang - th) / 2)**2)
    return float((wt * pk**1.5).sum())


def cantor(depth):
    p = np.zeros(1)
    for j in range(depth):
        p = np.concatenate([p, p + 2 * 3.0**-(j + 1)])
    return p


worst = np.inf
for trial in range(60):
    parts, w = [cantor(12), rng.uniform(0, 2 * np.pi, 3), np.linspace(0, 2 * np.pi, 20001)[:-1]], rng.dirichlet([1, 1, 1])
    ang = np.concatenate(parts)
    wt = np.concatenate([np.full(len(p), q / len(p)) for p, q in zip(parts, w)])
    th = rng.choice(ang)
    for r in rng.uniform(0, 7, 6):
        gap = np.abs((ang - th + np.pi) % (2 * np.pi) - np.pi)
        worst = min(worst, field(ang, wt, th, r) / (np.exp(1.5 * r) / 27 * wt[gap <= np.exp(-r)].sum()))
report("item 1: E >= (1/27) e^{3r/2} mu(arc) at every r, not only large r", worst >= 1, f"smallest ratio {worst:.2f}")

# ---------------------------------------------------------------- items 2 and 4: infinite area, torsion AND one cusp
# Gamma = <S: z -> -1/z, T: z -> z+3>. Finitely generated, one cusp, torsion of order 2, infinite area
# (its fundamental domain |x|<3/2, |z|>1 meets the real line in 1<|x|<3/2). So "one cusp" alone does not
# give uniqueness, and torsion does no harm.
LAM = 3.0


def orbit(depth, nmax):
    """matrices for reduced words S T^n S T^m ... (free product Z_2 * Z), pruned by size"""
    S = np.array([[0, -1.], [1, 0]])
    out, layer = [np.eye(2)], [np.eye(2)]
    ns = [n for n in range(-nmax, nmax + 1) if n]
    Ts = {n: np.array([[1, n * LAM], [0, 1]]) for n in ns}
    first = [Ts[n] for n in ns]
    out += first
    layer = [np.eye(2)] + first
    for _ in range(depth):
        new = [S @ g for g in layer]
        out += new
        tn = [Ts[n] @ g for g in new for n in ns if abs((Ts[n] @ g)).max() < 400]
        out += tn
        layer = tn
    return np.array(out)


G = orbit(5, 25)


def series(z, a, b, npt=40):
    """sum over Gamma of the integral over (a,b) of P(gamma z, t)^{3/2} dt, with P = y/((x-t)^2+y^2)"""
    w = (G[:, 0, 0] * z + G[:, 0, 1]) / (G[:, 1, 0] * z + G[:, 1, 1])
    t, wt = np.polynomial.legendre.leggauss(npt)
    t = (a + b) / 2 + (b - a) / 2 * t
    wt = wt * (b - a) / 2
    x, y = w.real[:, None], w.imag[:, None]
    return float((((y / ((x - t)**2 + y**2))**1.5) @ wt).sum())


z0 = 0.31 + 1.4j
f1 = lambda z: series(z, 1.10, 1.20)
f2 = lambda z: series(z, 1.30, 1.40)
inv = max(abs(f(g) / f(z0) - 1) for f in (f1, f2) for g in (z0 + LAM, -1 / z0))
report("item 2: solution built on a free arc is invariant (order-2 torsion, one cusp, infinite area)", inv < 5e-3, f"{len(G)} words, relative error {inv:.1e}")
h = 1e-2
eig = [(f(z0 + h) + f(z0 - h) + f(z0 + 1j * h) + f(z0 - 1j * h) - 4 * f(z0)) / h**2 * z0.imag**2 / f(z0) for f in (f1, f2)]
report("item 2: ... eigenvalue 3/4", max(abs(e - .75) for e in eig) < 2e-3, [round(e, 5) for e in eig])
rat = [f1(z) / f2(z) for z in (1.15 + .05j, 1.35 + .05j, z0)]
report("item 2: ... and two arcs give two different solutions", max(rat) / min(rat) > 50, [f"{q:.3g}" for q in rat])
# item 4 on the same surface: straight down at x inside the free interval (distance r = -log y)
for x, lab in ((1.15, "inside the arc"), (1.25, "outside it")):
    ys = np.array([.002, .001])
    v = [series(x + 1j * y, 1.10, 1.20, 1500) for y in ys]
    sl = np.log(v[1] / v[0]) / np.log(ys[0] / ys[1])
    report(f"item 4: growth exponent out of the flaring end, {lab}, at most 1/2 up to the edge effect of the arc", sl < .51, round(sl, 3))

# ---------------------------------------------------------------- item 3: a cusp with c_i = 0
mp.mp.dps = 20


def eis(z):                                                   # sum' y^{3/2}/|mz+n|^3 from its Fourier series
    x, y = mp.mpf(z.real), mp.mpf(z.imag)
    s = 2 * mp.zeta(3) * y**1.5 + 4 * mp.zeta(2) / mp.sqrt(y)
    for n in range(1, int(8 / y) + 6):
        s += 16 * mp.pi * mp.sqrt(y) * n * sum(mp.mpf(d)**-2 for d in range(1, n + 1) if n % d == 0) * mp.besselk(1, 2 * mp.pi * n * y) * mp.cos(2 * mp.pi * n * x)
    return s


brute = sum(1.4**1.5 / abs(m * (0.3 + 1.4j) + n)**3 for m in range(-400, 401) for n in range(-400, 401) if (m, n) != (0, 0))
brute += 2 * mp.pi * mp.sqrt(1.4) / 400 * 0.9              # rough size of the part of the sum left out
report("item 3: Eisenstein series, Fourier form against direct sum", abs(brute / eis(0.3 + 1.4j) - 1) < 1e-3, f"{float(brute):.4f} {float(eis(0.3+1.4j)):.4f}")
# series of the cusp at infinity of Gamma_0(2): 2^{3/2}E(2z) - E(z), up to a positive factor
e2 = lambda z: 2**1.5 * eis(2 * z) - eis(z)
at0 = [float(e2(-1 / (0.2 + 1j * Y)) * mp.sqrt(Y)) for Y in (3, 6, 9)]       # -1/z carries the cusp 0 to infinity
report("item 3: Fourier form is unchanged under z -> -1/z", abs(eis(.21 + .4j) / eis(-1 / (.21 + .4j)) - 1) < 1e-12)
report("item 3: at the other cusp of Gamma_0(2) it is positive and falls as y^{-1/2}", min(at0) > 0 and abs(at0[2] / at0[1] - 1) < 1e-3, [round(a, 4) for a in at0])
d = sp.symbols("d", positive=True)
report("item 3: rates 1/sqrt8 and 1/sqrt72", sp.simplify(sp.sqrt(2) * sp.Rational(3, 2) / 6 - 1 / sp.sqrt(8)) == 0 and sp.simplify(sp.sqrt(2) * sp.Rational(1, 2) / 6 - 1 / sp.sqrt(72)) == 0)

# ---------------------------------------------------------------- item 5: string states against the graviton pole
mp.mp.dps = 60


def VS(s, T):                                                 # closed string tree, t = -T, u = T - s, poles at whole numbers
    u = T - s
    g = mp.gamma
    return g(-s) * g(T) * g(-u) / (g(1 + s) * g(1 - T) * g(1 + u))


ok = True
for T, n in itertools.product((mp.mpf("2.5"), mp.mpf("7.3")), range(0, 6)):
    eps = mp.mpf(10)**-25
    ok &= abs(eps * VS(n + eps, T) / (mp.binomial(T, n)**2 / T**2) - 1) < 1e-15
report("item 5: residues of the closed string tree are C(T,n)^2/T^2, all of one sign", ok)
q = mp.mpc("3.7", "0.9")
report("item 5: at T = 1, 2, 7, 40 the whole amplitude is zero (1/Gamma(1-T) = 0), so nothing above T is left over",
       all(mp.rgamma(1 - T) == 0 for T in (1, 2, 7, 40)))
full = max(abs(sum(mp.binomial(T, n)**2 * (1 / (q - n) + 1 / (T - q - n)) for n in range(T + 1))) for T in (1, 2, 7, 40))
report("item 5: ... and the pole sum with the graviton included vanishes term by term", full < 1e-20)
fr = []
for T in ("0.5", "2.5", "10.5", "40.5", "80.5", "40.1", "40.9"):
    T = mp.mpf(T)
    s = mp.mpc(0, 1) * 1000 * T
    term = [mp.binomial(T, n)**2 * (1 / (s - n) + 1 / (T - s - n)) for n in range(1, int(T) + 2)]
    fr.append((str(T), *(round(float(mp.re(sum(x) / (1 / s + 1 / (T - s)))), 4) for x in (term[:-1], term))))
report("item 5: other T: (T, states up to T, states up to the next whole number), over the graviton pole", all(abs(x[2] + 1) < .02 for x in fr[3:]), fr)
report("item 5: '99% in general' is wrong for states up to T alone: just below a whole number it fails", abs(fr[-1][1] + 1) > .3, fr[-1])

# ---------------------------------------------------------------- item 6: solving (5.40), lengths, five numbers
sg, l, k, c1 = sp.symbols("sigma l k c1", real=True)
a = dict(a1=-sp.Rational(1, 2), a2=sp.Rational(3, 7), a3=sp.Rational(3, 14), a4=sp.Rational(27, 49), a5=-sp.Rational(9, 14))
pF, pC = -sp.Rational(9, 14), sp.Rational(6, 7)
roots = sp.roots(sp.Symbol("p")**2 - a["a3"] * sp.Symbol("p") - a["a4"])
report("item 6: sigma exponents allowed by the second equation are -9/14 and 6/7", set(roots) == {pF, pC})
report("item 6: first equation gives eigenvalue 3/4 on the F term and 0 on the C term", a["a1"] * pF + a["a2"] == sp.Rational(3, 4) and a["a1"] * pC + a["a2"] == 0)
b = sp.symbols("b1:6")
s5 = sp.solve([b[4] - pF, pF**2 - b[2] * pF - b[3], pC**2 - b[2] * pC - b[3], b[0] * pF + b[1] - sp.Rational(3, 4), b[0] * pC + b[1]], b, dict=True)
report("item 6: the two reductions plus 3/4 fix the five numbers uniquely", len(s5) == 1 and [s5[0][x] for x in b] == list(a.values()))
# exponents by power counting. D dims: coefficient E/l_D^{8-D}, and 1/l_D^{D-2} multiplies the curvature
R, V = sp.symbols("R V", positive=True)                       # circle in l_10 = 1; torus area in l_11 = 1
l9 = R**(-sp.Rational(1, 7))
eF = sp.simplify(R * l9)                                      # E9/l9^{-1} = R E10 (l10 = 1)
l9m = V**(-sp.Rational(1, 7))
eC = sp.simplify(V * l9m)
RofV = V**(-sp.Rational(3, 4))                                # l9^7 = l10^8/R = l11^9/V and R = l11^3/V
report("item 6: circle and torus reduction give V^{-9/14} F and V^{6/7}, so sigma = log(torus area in 11-d Planck units)",
       sp.simplify(eF.subs(R, RofV) / V**pF) == 1 and sp.simplify(eC / V**pC) == 1)
# canonical length: for D+1 -> D with -(1/2)(d phi)^2 the radius in (D+1)-d Planck units is exp(-sqrt((D-2)/(2(D-1))) phi)
r9 = sp.sqrt(sp.Rational(7, 16))
report("item 6: circle reduction (standard Kaluza-Klein) gives |slope of log E| = 3/(2 sqrt7) for the F term", sp.simplify(sp.Rational(6, 7) * r9 - 3 / (2 * sp.sqrt(7))) == 0)
report("item 6: 1009.0743 (2.5)-(2.7): torus area exp(-(sqrt7/3) v2), E = exp(-(2/sqrt7) v2); so dl = (3/sqrt7) dsigma",
       sp.simplify(sp.Rational(6, 7) * sp.sqrt(7) / 3 - 2 / sp.sqrt(7)) == 0 and sp.simplify(-pF * sp.sqrt(7) / 3 - 3 / (2 * sp.sqrt(7))) == 0)
lap = lambda p, lam: lam + sp.Rational(7, 9) * p**2
report("item 6: true Laplacian gives 15/14 on F and 4/7 on C; the drift (1/3) d_sigma makes both 6/7",
       (lap(pF, sp.Rational(3, 4)), lap(pC, 0)) == (sp.Rational(15, 14), sp.Rational(4, 7)) and lap(pF, sp.Rational(3, 4)) + pF / 3 == lap(pC, 0) + pC / 3 == sp.Rational(6, 7))

# ---------------------------------------------------------------- item 7: random tests of (c) and (d)
s7 = np.sqrt(7)
top, bad = 0, np.inf
for _ in range(400):
    n = rng.integers(1, 5)
    ang, wt = rng.uniform(0, 2 * np.pi, n), 10**rng.uniform(-3, 3, n)
    Fp = wt.sum()                                             # P = 1 at the base point; grad log P = unit vector to the boundary point
    gF = 1.5 * np.hypot((wt * np.cos(ang)).sum(), (wt * np.sin(ang)).sum())
    C = 10**rng.uniform(-3, 3)
    top = max(top, np.hypot(gF, -1.5 / s7 * Fp + 2 / s7 * C) / (Fp + C) * np.sqrt(2) / 6)
    dd = rng.uniform(0, 6)
    L = np.sqrt(2) * dd
    Ebest = max([Fp * np.exp(-1.5 / s7 * L) + C * np.exp(2 / s7 * L)] +
                [field(ang, wt, t, L * np.sqrt(7) / 4) * np.exp(1.5 / s7 * L * .75) + C * np.exp(-2 / s7 * L * .75) for t in np.linspace(0, 2 * np.pi, 241)])
    lam_ratio = (Ebest / (Fp + C))**(-1 / 6)
    bad = min(bad, np.pi**(1 / 6) * np.exp(-np.sqrt(2 / 63) * dd) / lam_ratio)
report("item 7(c): slope of log Lambda at most 1/sqrt7 = 0.37796", top <= 1 / s7 + 1e-12, f"largest found {top:.5f}")
report("item 7(d): bound with pi^{1/6} and sqrt(2/63) holds", bad >= 1, f"smallest margin {bad:.3f}")
# direction split used above: along l by 3/(2 sqrt7) parts, in H^2 by 1/2 part -> cosines 3/4 and sqrt7/4
report("item 7(d): cosines 3/4 and sqrt7/4, growth 2/sqrt7", abs(1.5 / s7 / (2 / s7) - .75) < 1e-12 and abs(.5 / (2 / s7) - s7 / 4) < 1e-12)
report("item 7(d),(e): rates sqrt(2/63) and 1/sqrt56", abs(2 / s7 * np.sqrt(2) / 6 - np.sqrt(2 / 63)) < 1e-14 and abs(1.5 / s7 * np.sqrt(2) / 6 - 1 / np.sqrt(56)) < 1e-14)
report("item 7: 'only the one equation' rate 1/(3 sqrt7) = sqrt(2/7) x sqrt2/6", abs((np.sqrt(8 / 7) - np.hypot(1 / (2 * s7), .5)) * np.sqrt(2) / 6 - 1 / (3 * s7)) < 1e-14)
# sharpness of (c) and planted failure: a negative C breaks the bound
report("item 7: planted failure, C < 0 breaks the slope bound", np.hypot(1.5, -1.5 / s7 - 2 / s7 * .9) / .1 * np.sqrt(2) / 6 > 1 / s7)

# ---------------------------------------------------------------- items 8 and 9: constants by Lie algebra, not from (6.2)
def cartan(edges, n):
    A = 2 * sp.eye(n)
    for i, j in edges:
        A[i, j] = A[j, i] = -1
    return A.inv()


def eig_series(Ainv, node, s):                                # e^{<2s w,.>} has eigenvalue 2 s^2 <w,w> - 2 s <w,rho>
    return 2 * s**2 * Ainv[node, node] - 2 * s * sum(Ainv[node, :])


def E_n(n):                                                   # chain 0-1-...-(n-2), extra node n-1 joined to node 2 from the left end (1-3-4-5..., 2 on 4)
    return cartan([(i, i + 1) for i in range(n - 2)] + [(2, n - 1)], n)


s = sp.symbols("s")
A1, A2, A4 = cartan([], 1), cartan([(0, 1)], 2), cartan([(0, 1), (1, 2), (2, 3)], 4)
D5 = cartan([(0, 1), (1, 2), (2, 3), (2, 4)], 5)
th = sp.Rational(3, 2)
got = {7: eig_series(A4, 0, th), 6: eig_series(D5, 0, th), 5: eig_series(E_n(6), 0, th), 4: eig_series(E_n(7), 0, th), 3: eig_series(E_n(8), 0, th)}
want = {D: sp.Rational(3 * (11 - D) * (D - 8), D - 2) for D in got}
report("item 9: eigenvalue 3(11-D)(D-8)/(D-2) is negative and matches the group theory in D = 7, 6, 5, 4, 3", got == want and max(got.values()) < 0, got)
sl3, sl2 = eig_series(A2, 0, s), eig_series(A1, 0, s)
c3 = sp.diff(sl3, s).subs(s, th) * sp.pi**th / sp.gamma(th)   # pole of a lattice sum in n dims, unit volume: pi^{n/2}/Gamma(n/2)
c2 = sp.diff(sl2, s).subs(s, 1) * sp.pi / sp.gamma(1)
report("item 8: both eigenvalues vanish in D = 8, and (slope x residue) gives 4 pi + 2 pi = 6 pi", sl3.subs(s, th) == 0 and sl2.subs(s, 1) == 0 and sp.simplify(c3 + 2 * c2 - 6 * sp.pi) == 0, (c3, 2 * c2))
print("\nALL OK" if ALL else "\nSOMETHING FAILED")
