"""Checks for T05-106. Run: python verify.py   (one to three minutes; NumPy, SciPy, SymPy, mpmath)

Units H = c = 1. Flat-slicing chart: ds^2 = (-d eta^2 + dx^2)/eta^2, eta in R without 0.
eta < 0 is the expanding half, eta > 0 the contracting half, X(-eta, x) = -X(eta, x).
A traceless conserved source keeps those properties when rescaled: b_flat = b_dS / eta^6.
"""
import itertools, math, sys
import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []


def check(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + (f"   [{extra}]" if extra else ""))
    if not ok:
        FAILS.append(name)


# ------------------------------------------------------------------ 1. helicity signs
R3 = range(3)


def projectors(khat):
    """Spin-2 helicity 2, 1, 0 projectors and the two odd (handed) forms, as 9x9 arrays."""
    n = sp.Matrix(khat)
    P = sp.eye(3) - n * n.T
    eps = lambda a, b: sum(sp.LeviCivita(a, b, c) * n[c] for c in R3)

    def tens(fn):
        return {(a, b, c, d): fn(a, b, c, d) for a in R3 for b in R3 for c in R3 for d in R3}
    p2 = tens(lambda a, b, c, d: (P[a, c]*P[b, d] + P[a, d]*P[b, c] - P[a, b]*P[c, d]) / 2)
    p1 = tens(lambda a, b, c, d: (P[a, c]*n[b]*n[d] + P[a, d]*n[b]*n[c]
                                  + P[b, c]*n[a]*n[d] + P[b, d]*n[a]*n[c]) / 2)
    q = lambda a, b: n[a]*n[b] - sp.Rational(1, 3)*(1 if a == b else 0)
    p0 = tens(lambda a, b, c, d: sp.Rational(3, 2)*q(a, b)*q(c, d))
    o2 = tens(lambda a, b, c, d: (eps(a, c)*P[b, d] + eps(a, d)*P[b, c]
                                  + eps(b, c)*P[a, d] + eps(b, d)*P[a, c]) / 4)
    o1 = tens(lambda a, b, c, d: (eps(a, c)*n[b]*n[d] + eps(a, d)*n[b]*n[c]
                                  + eps(b, c)*n[a]*n[d] + eps(b, d)*n[a]*n[c]) / 2)
    return [p2, p1, p0, o2, o1]


def _projector_jets():
    """Projectors with their first and second derivatives at k = (1, 2, 2), exactly."""
    k = sp.symbols("k1:4", real=True)
    kk = sp.sqrt(sum(x*x for x in k))
    pt = dict(zip(k, (1, 2, 2)))
    jets = []
    for form in projectors([x/kk for x in k]):
        jet = {}
        for key, v in form.items():
            g = [sp.diff(v, x) for x in k]
            jet[key] = (sp.nsimplify(v.subs(pt)), [e.subs(pt) for e in g],
                        [[sp.diff(e, y).subs(pt) for y in k] for e in g])
        jets.append(jet)
    return jets


JETS = _projector_jets()


def ward_solutions(lam):
    """All forms k^(2 lam) (c2 P2 + c1 P1 + c0 P0 + handed) killed by special conformal maps."""
    Db = sp.Rational(3, 2) + lam                      # weight of the two-point function
    kv, n2 = [sp.Integer(1), sp.Integer(2), sp.Integer(2)], 9
    dl = lambda i, j: 1 if i == j else 0
    s1 = [2*lam*x/n2 for x in kv]                     # derivatives of k^(2 lam), over k^(2 lam)
    s2 = [[2*lam*dl(i, j)/sp.Integer(n2) + 2*lam*(2*lam-2)*kv[i]*kv[j]/sp.Integer(n2**2)
           for j in R3] for i in R3]

    def grad(jet, key, i):
        v, g, _ = jet[key]
        return s1[i]*v + g[i]

    def hess(jet, key, i, j):
        v, g, H = jet[key]
        return s2[i][j]*v + s1[i]*g[j] + s1[j]*g[i] + H[i][j]
    rows = []
    for i in R3:
        for (a, b, c, d) in itertools.product(R3, repeat=4):
            if a > b or c > d:
                continue
            row = []
            for J in JETS:
                key = (a, b, c, d)
                v = kv[i]*sum(hess(J, key, j, j) for j in R3)
                v -= 2*sum(kv[j]*hess(J, key, j, i) for j in R3)
                v += 2*(Db - 3)*grad(J, key, i)
                for e in R3:
                    v += 2*(dl(i, a)*grad(J, (e, b, c, d), e) - dl(i, e)*grad(J, (e, b, c, d), a))
                    v += 2*(dl(i, b)*grad(J, (a, e, c, d), e) - dl(i, e)*grad(J, (a, e, c, d), b))
                row.append(sp.nsimplify(v))
            rows.append(row)
    return sp.Matrix(rows).nullspace()


def ft_weights(lam):
    """Second method: Fourier transform the position-space form (z.R(x).w)^2 / x^(2 Db)."""
    Db = mp.mpf(3)/2 + lam
    # FT of x^(-2a) is C(a) k^(2a-3); tensors in x become derivatives in k.
    C = lambda a: mp.pi**1.5 * 2**(3-2*a) * mp.gamma(1.5-a)/mp.gamma(a)
    # contract with fixed null z, w; use (z.x)^m (w.x)^m -> (-1)^m (z.d)^m (w.d)^m  (i^(2m))
    k = sp.symbols("k1:4", real=True)
    kk = sp.sqrt(sum(x*x for x in k))

    def term(z, w, m, a):
        e = kk**sp.nsimplify(2*a-3)
        for _ in range(m):
            e = sum(z[i]*sp.diff(e, k[i]) for i in R3)
            e = sum(w[i]*sp.diff(e, k[i]) for i in R3)
        return C(a)*(-1)**m*complex(e.subs({k[0]: 0, k[1]: 0, k[2]: 1}).evalf())
    eps = {2: (1, sp.I, 0), 1: None}
    out = []
    # null z, w chosen so that only one helicity contributes to z^a z^b P_h w^c w^d
    # general: value = sum_h c_h P_h(z,w); solve from several (z,w)
    vecs = [(1, sp.I, 0), (0, 1, sp.I), (1, 0, sp.I), (0, 1, -sp.I), (3, 5*sp.I, 4)]
    P2, P1, P0, *_ = projectors((0, 0, 1))
    A, y = [], []
    for z in vecs:
        for w in vecs:
            zw = complex(sum(z[i]*w[i] for i in R3))
            v = zw**2*term(z, w, 0, Db) - 4*zw*term(z, w, 1, Db+1) + 4*term(z, w, 2, Db+2)
            y.append(complex(v))
            A.append([complex(sum(P[(a, b, c, d)]*z[a]*z[b]*w[c]*w[d]
                      for a in R3 for b in R3 for c in R3 for d in R3)) for P in (P2, P1, P0)])
    sol, res, *_ = np.linalg.lstsq(np.array(A), np.array(y), rcond=None)
    assert np.allclose(np.array(A) @ sol, y, atol=1e-8*np.abs(y).max())
    return (sol/sol[0]).real


print("1. Signs of the invariant form (lambda = decay index; blind sources have 5/2, 7/2, ...)")
for lam in (sp.Rational(3, 10), sp.Rational(1), sp.Rational(5, 2), sp.Rational(7, 2), sp.Rational(9, 2)):
    ns = ward_solutions(lam)
    half = sp.Rational(1, 2)
    r1 = (3*half - lam)/(3*half + lam)
    r0 = r1*(half - lam)/(half + lam)
    ok = len(ns) == 1
    v = ns[0]/ns[0][0]
    ok = ok and list(v) == [1, r1, r0, 0, 0]
    check(f"lambda={lam}: one invariant form, weights 1 : {r1} : {r0}", ok)
    if lam == sp.Rational(3, 10):
        check("  planted: allowed mass gives a positive form", r1 > 0 and r0 > 0)
    else:
        check("  signs clash, so no positive form", min(r1, r0) < 0)
for lam in (0.3, 1.003, 2.503, 3.497, 12.31):
    w = ft_weights(mp.mpf(lam))
    r1 = (1.5-lam)/(1.5+lam)
    r0 = r1*(0.5-lam)/(0.5+lam)
    check(f"second method (Fourier transform), lambda={lam}", np.allclose(w, [1, r1, r0], atol=1e-6),
          "weights %.4f %.4f %.4f" % tuple(w))


# ------------------------------------------------------------------ 2. blind sources
print("\n2. Blind sources, written on the glued flat space")
et, K = sp.symbols("eta k", positive=True)
METRIC = sp.diag(-1, 1, 1, 1)


def jl(l):
    z = K*et
    return sp.expand(sp.expand_func(sp.jn(l, z)).rewrite(sp.sin))


def mode(h, l):
    """Upper-index source b^{mu nu}, wave exp(i k z), helicity h. One free function each."""
    b = sp.zeros(4)
    if h == 2:
        b[1, 2] = b[2, 1] = jl(l)/et**2
    if h == 1:
        V = jl(l)/et
        b[0, 1] = b[1, 0] = V
        b[1, 3] = b[3, 1] = sp.I*sp.diff(V, et)/K
    if h == 0:
        B = jl(l)
        Z = sp.I*sp.diff(B, et)/K
        L = sp.I*sp.diff(Z, et)/K
        b[0, 0], b[0, 3], b[3, 0], b[3, 3] = B, Z, Z, L
        b[1, 1] = b[2, 2] = (B - L)/2
    return b


def d(mu, f):                       # lower-index derivative
    return sp.diff(f, et) if mu == 0 else (sp.I*K*f if mu == 3 else 0*f)


def box(f):
    return -sp.diff(f, et, 2) - K**2*f


def P2(h):
    """The conformally invariant operator (linearised Weyl, then its adjoint): p^4 x spin-2 part."""
    up = lambda mu, f: METRIC[mu, mu]*d(mu, f)
    R4 = range(4)
    div = [sum(d(a, h[a, n]) for a in R4) for n in R4]                 # d_a h^{a n}
    dd = sum(d(n, div[n]) for n in R4)
    tr = sum(METRIC[a, a]*h[a, a] for a in R4)
    s = box(tr) - dd                                                   # theta^{ab} h_ab
    out = sp.zeros(4)
    for m in R4:
        for n in R4:
            t = box(box(h[m, n])) - box(up(m, div[n])) - box(up(n, div[m])) + up(m, up(n, dd))
            out[m, n] = t - (METRIC[m, n]*box(s) - up(m, up(n, s)))/3
    return out


num = {et: sp.Rational(7, 5), K: sp.Rational(3, 2)}
for h in (2, 1, 0):
    for l in (2, 3, 5):
        b = mode(h, l)
        cons = max(abs(sp.N(sum(d(a, b[a, n]) for a in range(4)).subs(num))) for n in range(4))
        trace = abs(sp.N(sum(METRIC[a, a]*b[a, a] for a in range(4)).subs(num)))
        lam2 = sp.Rational(2*l+1, 2)**2
        c = (sp.Rational(9, 4) - lam2)*(sp.Rational(1, 4) - lam2)       # m^2 (m^2 - 2)
        res = (P2(et**4*b) - c*b).subs(num)
        err = max(abs(sp.N(e, 30)) for e in res)
        check(f"helicity {h}, l={l}: conserved, traceless, massive eigen-source, m^2(m^2-2)={c}",
              cons < 1e-12 and trace < 1e-12 and err < 1e-12, f"err {float(err):.0e}")

# Potentials with an electric part only, W^{0i0j} = E_ij, W^{0ijk} = 0 (used in step 2 of the proof)
f0 = sp.Function("f")(et)
dl3 = lambda i, j: 1 if i == j else 0


def cstar(E):
    """b^{mu nu} = d_a d_b W^{mu a nu b} for the Weyl-type tensor with electric part E (3x3)."""
    R4 = range(4)

    def W(m, a, n, b):
        if m == a or n == b:
            return 0
        if m == 0 or a == 0:
            if n != 0 and b != 0:
                return 0
            sign = (1 if m == 0 else -1)*(1 if n == 0 else -1)
            return sign*E[(a if m == 0 else m)-1, (b if n == 0 else n)-1]
        if n == 0 or b == 0:
            return 0
        i, j, k_, l_ = m-1, a-1, n-1, b-1
        return dl3(i, k_)*E[j, l_] + dl3(j, l_)*E[i, k_] - dl3(i, l_)*E[j, k_] - dl3(j, k_)*E[i, l_]
    return sp.Matrix(4, 4, lambda m, n: sum(d(a, d(b, W(m, a, n, b) + 0*et))
                                            for a in R4 for b in R4))


E2 = sp.Matrix([[0, f0, 0], [f0, 0, 0], [0, 0, 0]])
E1 = sp.Matrix([[0, 0, f0], [0, 0, 0], [f0, 0, 0]])
E0 = sp.Matrix([[-f0/2, 0, 0], [0, -f0/2, 0], [0, 0, f0]])
B2, B1, B0 = cstar(E2), cstar(E1), cstar(E0)
ok = sp.simplify(B2[1, 2] - (sp.diff(f0, et, 2) - K**2*f0)) == 0
ok = ok and sp.simplify(B1[0, 1]**2 - (sp.I*K*sp.diff(f0, et))**2) == 0
ok = ok and sp.simplify(B0[0, 0] + K**2*f0) == 0
for B_ in (B2, B1, B0):
    ok = ok and all(sp.simplify(sum(d(a, B_[a, n]) for a in range(4))) == 0 for n in range(4))
    ok = ok and sp.simplify(sum(METRIC[a, a]*B_[a, a] for a in range(4))) == 0
check("electric potentials: helicity 2 gives f''-k^2 f, helicity 1 gives +-ik f', helicity 0 gives -k^2 f", ok)

# The span: monomials from spherical Bessel functions (Neumann series)
z = mp.mpf("3.7")
for m in (2, 3, 4):
    # z^m = sum_j a_j j_{m+2j}(z)
    s = mp.mpf(0)
    mu = m + mp.mpf(1)/2
    for j in range(40):
        s += (mu+2*j)*mp.gamma(mu+j)/mp.factorial(j)*mp.besselj(mu+2*j, z)
    s *= 2**mu*z**(-mp.mpf(1)/2)
    check(f"blind functions add up to the monomial eta^{m}", abs(s - z**m) < 1e-12*z**m)


# ------------------------------------------------------------------ 3. they are blind
print("\n3. Pairings with the invariant quantum kernels, and Einstein's causal response (k = 1)")
mp.mp.dps = 25


def u(nu, e):
    """Transverse-traceless wave of mass^2 = 9/4 + nu^2 in the invariant vacuum (contracting half,
    continued below eta = 0). H^(2) is written through K for accuracy. nu = 3i/2: graviton."""
    e = mp.mpc(e)
    return mp.sqrt(e)**3*mp.besselk(1j*nu, 1j*e)


def grav(e):
    return (1 + 1j*e)*mp.exp(-1j*e)


beta = lambda l: (lambda e: mp.sqrt(mp.pi/(2*e))*mp.besselj(l+mp.mpf(1)/2, e)/e**2)
# The waves are analytic below the real axis. These contours slope down, where the integrand settles.
down, left = mp.mpc(1, -1), mp.mpc(-1, -1)
CUTS = [0, 1, 3, 10, 40, mp.inf]


def full(f, b):          # whole glued space, passing below eta = 0
    s0 = mp.mpc(0, -0.5)
    F = lambda e: f(e)*b(e)
    return (mp.quad(lambda t: down*F(s0+down*t), CUTS) - mp.quad(lambda t: left*F(s0+left*t), CUTS))


half = lambda f, b: mp.quad(lambda t: down*f(down*t)*b(down*t), [mp.mpf(10)**-15] + CUTS[1:])
for l in (2, 3, 6):
    a, h = abs(full(grav, beta(l))), abs(half(grav, beta(l)))
    check(f"graviton, l={l}: zero over the whole space, not over one half", a < 1e-8 and h > 1e-3,
          f"whole {float(a):.0e}, half {float(h):.1e}")
for nu in (0.4, 2.0):
    a, h = abs(full(lambda e: u(nu, e), beta(3))), abs(half(lambda e: u(nu, e), beta(3)))
    check(f"massive spin-2, nu={nu}, l=3", a < 1e-8 and h > 1e-4, f"whole {float(a):.0e}, half {float(h):.1e}")
g = lambda w: (lambda e: mp.exp(-(e-2)**2/200)*mp.cos(w*e))
real_line = lambda f, b: mp.quad(lambda x: f(x)*b(x), list(range(-128, 133, 10)))
a, b_ = abs(real_line(grav, g(0.1))), abs(real_line(grav, g(1.3)))
check("planted: a source that oscillates faster than k IS seen", b_ > 0.01 and a < 1e-10,
      f"{float(b_):.2f} against {float(a):.0e}")

# KT2: Einstein's retarded response, switched off by causality after eta1, must fail the test.
eta1 = 2.0
ret = lambda e: mp.im(grav(eta1)*mp.conj(grav(e)))
vals = [mp.quad(lambda e: ret(e)*beta(l)(e), [1e-15, 1, eta1]) for l in (2, 3, 4)]
check("KT2: the causal (retarded) response feels blind sources, so finite noise forbids it",
      all(abs(v) > 1e-4 for v in vals), " ".join("%.2e" % float(v) for v in vals))
sym = [abs(mp.re(full(lambda e: mp.conj(grav(eta1))*grav(e), beta(l)))) for l in (2, 3, 4)]
check("planted: the invariant kernel itself, used as a non-causal response, passes",
      all(s < 1e-8 for s in sym) , " ".join("%.0e" % float(s) for s in sym))


# ------------------------------------------------------------------ 4. horizon decoherence
print("\n4. Published result: a held mass superposition still decoheres (2301.00026, eq 4.9)")
# Tidal field on a geodesic: waves give (eta eta')^3/(eta-eta')^6 = [2 sinh(t/2)]^-6
w = sp.symbols("w")
t_im = mp.mpf("0.9")      # shift t -> t - i t_im is allowed by analyticity (0 < t_im < 2 pi)


def spectrum(om):
    f = lambda t: mp.exp(1j*om*mp.mpc(t, -t_im))/(-(2*mp.sinh(mp.mpc(t, -t_im)/2))**6)
    return mp.re(mp.quad(f, [-40, -10, -3, 0, 3, 10, 40]))


exact = lambda om: 2*mp.pi*om*(om**2+1)*(om**2+4)/120/(1-mp.exp(-2*mp.pi*om))
for om in (1e-4, 0.5, 2.0):
    check(f"tidal noise at frequency {om} H", abs(spectrum(om)-exact(om)) < 1e-8*exact(om),
          f"{float(spectrum(om)):.6f}")
check("non-zero at zero frequency, so the rate scales as H^5 x (quadrupole)^2",
      abs(spectrum(1e-6) - mp.mpf(4)/120) < 1e-6)


# ------------------------------------------------------------------ 5. size of any escape
print("\n5. Only the expanding half (eta < 0): a packet of physical wavenumber k and width sqrt(k/H) in phase")
print("      This width sets the exponent. Shorter packets aren't suppressed (see referee/expanding_half.py).")


def packet(Kp, f):
    """Gaussian packet of width sqrt(Kp) in k eta, centred at k eta = -Kp, cut off at eta = 0.
    The wave is analytic below the real axis, so the contour goes through the saddle point."""
    Kp = mp.mpf(Kp)
    b = lambda e: mp.exp(-(e+Kp)**2/(2*Kp))
    along = mp.quad(lambda x: f(mp.mpc(x, -Kp))*b(mp.mpc(x, -Kp)),
                    [-Kp-12*mp.sqrt(Kp), -Kp-4*mp.sqrt(Kp), -Kp, -Kp+4*mp.sqrt(Kp), 0]
                    if Kp > 16 else [-Kp-12*mp.sqrt(Kp), -Kp, 0])
    up = mp.quad(lambda y: 1j*f(mp.mpc(0, y))*b(mp.mpc(0, y)), [-Kp, -4, -1, -mp.mpf(10)**-12])
    return abs(along + up)


def heavy(nu):                                  # expanding half, decays below the real axis
    return lambda e: mp.sqrt(-e)**3*mp.besselk(1j*nu, 1j*e)


for name, f in (("graviton", grav), ("massive, nu=1", heavy(1.0)), ("massive, nu=4", heavy(4.0))):
    Ks = [10, 20, 40, 80, 160]
    amps = [packet(q, f) for q in Ks]
    slopes = [float(mp.log(amps[i]/amps[i+1])/(Ks[i+1]-Ks[i])) for i in range(len(Ks)-1)]
    check(f"{name}: amplitude falls like exp(-k/2H) for this packet", abs(slopes[-1]-0.5) < 0.05,
          "slopes " + " ".join("%.3f" % s for s in slopes))
brute = abs(mp.quad(lambda e: grav(e)*mp.exp(-(e+10)**2/20), [-60, -40, -30, -20, -10, -5, 0]))
check("contour method agrees with direct integration at k = 10 H", abs(brute-packet(10, grav)) < 1e-8*brute,
      f"{float(brute):.4e}")
fast = abs(mp.quad(lambda e: grav(e)*mp.exp(-(e+40)**2/80)*mp.cos(1.2*e), list(range(-120, 1, 8))))
check("planted: a packet that oscillates faster than k isn't suppressed", fast > 1, f"{float(fast):.1e}")

RH = 1/(67.4e3/3.0857e22*math.sqrt(0.685)/2.99792458e8)
for kphys, lab in ((1.0, "wavelength 6.3 m"), (2*math.pi/1e-3, "wavelength 1 mm"), (2*math.pi/1.496e11, "wavelength 1 au")):
    kk = kphys*RH
    print(f"      {lab}: k R_H = {kk:.2e}, response to this packet suppressed by 10^-({kk/2/math.log(10):.1e}); packet lasts {math.sqrt(kk)/kphys/2.998e8:.1e} s")
T_hor = 1.0546e-34*RH**5/6.674e-11
print(f"      for contrast, eq (4.10) of 2301.00026 with 1 kg and 1 m: the horizon takes about {T_hor:.0e} s")

print("\n%d failed" % len(FAILS) if FAILS else "\nAll checks passed.")
sys.exit(bool(FAILS))
