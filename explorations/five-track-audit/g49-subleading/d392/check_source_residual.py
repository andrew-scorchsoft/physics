#!/usr/bin/env python3
"""Checks for SOURCE-RESIDUAL.md: moving a D(-1) by the boundary theory (a) or by the open mode (b).

Criteria, fixed before the first run:
  ZERO      the amputated one-leg residual is O(p^2) with no compensating pole, AND action + closed
            shift + measure sum to zero with every piece varied.
  NON-ZERO  some first-order diagram has a propagator forced on shell for generic N>=4 momenta, OR
            the one-leg sum has a remainder that no change of generator can absorb.
  UNDECIDED the sum needs a string amplitude that is not in either paper.
  The wrong-sign and dropped-piece controls must FAIL; otherwise the check proves nothing.
Run: python -B check_source_residual.py   (numpy, scipy, sympy; about a minute; not string data)
"""
import itertools, random
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from scipy.integrate import quad

FAILS = []
def report(name, ok, detail=""):
    print(f"[{'ok' if ok else 'FAIL'}] {name} {detail}")
    if not ok: FAILS.append(name)

# ---------------------------------------------------------------- 1. graded BV algebra
# generators 0..n-1 commuting, n.. anticommuting; monomial = (exponents, sorted odd tuple)
class P:
    nb = 0
    def __init__(s, d=None): s.d = {k: v for k, v in (d or {}).items() if v}
    def __add__(s, o):
        d = dict(s.d)
        for k, v in o.d.items(): d[k] = d.get(k, 0) + v
        return P(d)
    def scale(s, c): return P({k: c*v for k, v in s.d.items()})
    def __sub__(s, o): return s + o.scale(-1)
    def __mul__(s, o):
        d = {}
        for (e1, f1), v1 in s.d.items():
            for (e2, f2), v2 in o.d.items():
                if set(f1) & set(f2): continue
                f = f1 + f2
                sg = (-1)**sum(1 for i in range(len(f)) for j in range(i) if f[j] > f[i])
                k = (tuple(a+b for a, b in zip(e1, e2)), tuple(sorted(f)))
                d[k] = d.get(k, 0) + sg*v1*v2
        return P(d)
    def der(s, g, right=False):
        d = {}
        for (e, f), v in s.d.items():
            if g < P.nb:
                if e[g]:
                    e2 = e[:g] + (e[g]-1,) + e[g+1:]
                    d[(e2, f)] = d.get((e2, f), 0) + v*e[g]
            elif g in f:
                i = f.index(g)
                sg = (-1)**(len(f)-1-i) if right else (-1)**i
                d[(e, f[:i]+f[i+1:])] = d.get((e, f[:i]+f[i+1:]), 0) + sg*v
        return P(d)

# fields: phi (open translation), m (massive open), psi (closed) bosonic; eta, c fermionic
# antifields of eta, c commute; antifields of phi, m, psi anticommute
P.nb = 5
PAIRS = [(0, 5), (1, 6), (2, 7), (8, 3), (9, 4)]          # (field, antifield)
odd = lambda g: int(g >= P.nb)
def bracket(F, G):                                         # MSV (4.6)
    r = P()
    for q, a in PAIRS:
        r = r + F.der(q, True)*G.der(a) - F.der(a, True)*G.der(q)
    return r
def lap(F, kind="graded"):
    r = P()
    for q, a in PAIRS:
        t = F.der(a).der(q)
        if kind == "graded": r = r + t.scale((-1)**odd(q))
        else: r = r + F.der(a).der(q, True)                # MSV (5.3) read literally
    return r
def rnd(parity, rng, terms=14, deg=3):
    d = {}
    while len(d) < terms:
        f = tuple(sorted(rng.sample(range(5, 10), rng.choice([0, 2, 4] if parity == 0 else [1, 3]))))
        e = [0]*5
        for _ in range(rng.randint(0, deg)): e[rng.randrange(5)] += 1
        d[(tuple(e), f)] = Fr(rng.randint(-4, 4) or 1)
    return P(d)

def part1():
    rng = random.Random(3)
    good = bad = lit_even = lit_odd = True
    for _ in range(12):
        S, F = rnd(0, rng), rnd(1, rng)
        Q = bracket(S, S).scale(Fr(1, 2)) + lap(S)
        def drift(dS): return bracket(S, dS) + lap(dS) - bracket(Q, F)
        good &= not drift(bracket(S, F) + lap(F)).d        # dS=(S,F)+Delta F maps QME solutions to solutions
        bad &= not drift(bracket(S, F) - lap(F)).d
        lit_even &= not (lap(S) - lap(S, "literal")).d
        lit_odd &= not (lap(F) - lap(F, "literal")).d
    report("1a dS=(S,F)+Delta F carries the quantum master equation (exact, random S,F)", good)
    report("1b wrong measure sign is caught", not bad)
    report("1c MSV (5.3) equals graded Delta on even S, not on odd F", lit_even and not lit_odd)
    S = rnd(0, rng); star = P({((0,)*5, (5,)): Fr(1)})
    report("1d F=+phi* gives dS=+dS/dphi, no measure term",
           not (bracket(S, star) - S.der(0)).d and not lap(star).d)

# ---------------------------------------------------------------- 2. diagrams at low order
def part2():
    """Canonical closed legs. Order = -chi with legs: D surface 2g-2+b+n, closed surface 2g-2+n.
    Excess-0 pieces: one-leg discs. List every graph of total order R, flag propagators whose cut
    frees a D-less side, by number of externals |A| on it."""
    kinds = []                                             # (name, legs, order, touches D)
    for n in range(0, 5):
        if n >= 2: kinds.append((f"disc{n}", n, n-1, True))
        if n >= 1: kinds.append((f"annulus{n}", n, n, True))
        kinds.append((f"chi-1_{n}", n, n+1, True))         # three holes, or hole plus handle
        if n >= 3: kinds.append((f"sphere{n}", n, n-2, False))
        if n >= 1: kinds.append((f"torus{n}", n, n, False))
    def multisets(R, start=0):
        if R == 0: yield []; return
        for i in range(start, len(kinds)):
            if 0 < kinds[i][2] <= R:
                for r in multisets(R-kinds[i][2], i): yield [kinds[i]] + r
    def wire(slots, ext):
        if not slots: yield []; return
        a, rest = slots[0], slots[1:]
        yield from ([("leaf", a)] + w for w in wire(rest, ext))
        for e in ext: yield from ([("ext", a, e)] + w for w in wire(rest, [x for x in ext if x != e]))
        for b in rest: yield from ([("prop", a, b)] + w for w in wire([x for x in rest if x != b], ext))
    found, names = {}, {}
    for R in (1, 2):
        for N in (2, 3, 4, 5):
            for surf in multisets(R):
                slots = [(i, k) for i, s in enumerate(surf) for k in range(s[1])]
                for w in wire(slots, list(range(N))):
                    lines = [(x[1][0], x[2][0] if x[0] == "prop" else "D") for x in w if x[0] != "ext"]
                    exts = {i: sum(1 for x in w if x[0] == "ext" and x[1][0] == i) for i in range(len(surf))}
                    def side(start, skip):
                        seen, todo = {start}, [start]
                        while todo:
                            u = todo.pop()
                            for j, (p, q) in enumerate(lines):
                                if j == skip or u not in (p, q): continue
                                v = q if u == p else p
                                if v not in seen: seen.add(v); todo.append(v) if v != "D" else None
                        return seen
                    touches = lambda c: "D" in c or any(surf[i][3] for i in c if i != "D")
                    if any(not touches(side(i, None)) for i in range(len(surf))): continue   # purely perturbative factor
                    if R == 1 and N == 4:
                        key = "+".join(s[0] for s in surf); names.setdefault(key, set()).add(
                            (sum(exts.values()), sum(x[0] == "leaf" for x in w), sum(x[0] == "prop" for x in w)))
                    for j, (p, q) in enumerate(lines):
                        for s in {p, q} - {"D"}:
                            c = side(s, j)
                            if not touches(c):
                                found.setdefault((R, N), set()).add(sum(exts[i] for i in c))
    print("    first-order list at N=4, {surface: (externals, lines to one-leg discs, internal lines)}")
    for k, v in sorted(names.items()): print("     ", k, sorted(v))
    print("    |A| on D-less side of a cut line:", {k: sorted(v) for k, v in sorted(found.items())})
    forced = {k: sorted(a for a in v if a in (k[1]-1, k[1])) for k, v in found.items()}
    report("2a no line forced to an external momentum (|A|=N-1) or zero (|A|=N) at first order, N=4,5",
           not forced[(1, 4)] and not forced[(1, 5)])
    report("2b such lines do occur at N=3 first order and N=4 second order",
           2 in forced[(1, 3)] and 3 in forced[(2, 4)] and not forced.get((2, 5)))

# ---------------------------------------------------------------- 3. one-leg ledger, symbolic
def part3():
    """True theory in (y,q,a,ab,eta); frame x uses phi. S_x = pullback + log superjacobian, to O(g).
    q: internal closed mode. a: on-shell source, ab its partner, kinetic -Ke*a*ab."""
    x, f, q, a, g, K, Ke, l3, u0, u1, u2, B, w, c2 = sp.symbols("x phi q a g K Ke l3 u0 u1 u2 B w c2")
    j, e, v, v2, A, b, bb = [sp.Function(n) for n in ("j", "e", "v", "v2", "A", "b", "bb")]
    y = x + f + g*(f*(u0 + u1*a + u2*q) + c2*f**2*a)
    Q = q + f*b(x) + g*f*B*a
    et = 1 + g*f*w*a
    abshift = f*bb(x)
    def S(y, Q): return (-K*Q**2/2 + j(y)*Q + a*e(y)
                         + g*(a*v(y)*Q + v2(y)*Q**2/2 + l3*Q**3/6 + l3*a*Q**2/2 + A(y)*a))
    jac = sp.diff(y, f)*sp.diff(Q, q) - sp.diff(y, q)*sp.diff(Q, f)
    def trunc(E, n=1): return sum(sp.diff(E, g, k).subs(g, 0).doit()*g**k/sp.factorial(k) for k in range(n+1))
    SX = S(y, Q) - Ke*a*abshift + sp.log(jac) - sp.log(et)
    # vector field from (d_Z Phi) V = d_x Phi, truncated at O(g)
    M = sp.Matrix([[sp.diff(y, f), sp.diff(y, q)], [sp.diff(Q, f), sp.diff(Q, q)]])
    V = M.LUsolve(sp.Matrix([sp.diff(y, x), sp.diff(Q, x)]))
    vf, vq = [V[i] for i in (0, 1)]
    veta = -sp.diff(et, f)*vf/et                           # eta coefficient: (d_x - vf d_phi) log et
    vab = sp.diff(abshift, x) - vf*sp.diff(abshift, f)
    lhs = sp.diff(SX, x)
    act_open, act_closed = sp.diff(SX, f)*vf, sp.diff(SX, q)*vq
    div = sp.diff(vf, f) + sp.diff(vq, q)
    pt = {f: 0}
    def val(E):                                            # O(g^0), O(g) at phi=0
        E = [sp.diff(E, g, k).subs(g, 0).doit().subs(f, 0).doit() for k in (0, 1)]
        return [sp.simplify(sp.expand(t)) for t in E]
    L, O, C, D, E = map(val, (lhs, act_open, act_closed, div, veta))
    Z = val(-Ke*a*vab)
    tot = [sp.simplify(sp.expand(L[k] - O[k] - C[k] - D[k] + E[k] - Z[k])) for k in (0, 1)]
    report("3a dS_x = v.dS + sdiv v + residual, every field varied, O(1) and O(g)", tot == [0, 0])
    # the anticommuting field enters the superdivergence with a minus sign
    w1 = sp.simplify(sp.expand(tot[1] + 2*D[1])); w2 = sp.simplify(sp.expand(tot[1] - 2*E[1]))
    w3 = sp.simplify(sp.expand(tot[1] + C[1]))
    report("3b wrong boson-measure sign, wrong fermion sign, frozen closed field all caught",
           w1 != 0 and w2 != 0 and w3 != 0)
    ab_res = val(-Ke*a*vab)[0]
    report("3c residual is proportional to Ke (amputates to zero)", sp.simplify(ab_res.subs(Ke, 0)) == 0 and ab_res != 0,
           f"R0 = {ab_res}")
    # integrate the closed mode: W1 linear in a, by piece
    JJ = sp.diff(SX.subs(g, 0).doit(), q).subs(q, 0).doit()
    s1 = sp.expand(sp.diff(SX, g).subs(g, 0).doit())
    def phidiff(E): return sp.simplify((sp.diff(E, f) - sp.diff(E, x)).subs(f, 0).doit())
    T = lambda n, m: sp.simplify(sp.diff(s1, q, n, a, m).subs({q: 0, a: 0}).doit()/sp.factorial(n)/sp.factorial(m))
    a_src = sp.diff(SX.subs(g, 0).doit(), a).subs(a, 0).doit()
    pieces = {"annulus + measure terms in S_x": T(0, 1).subs(Ke, 0),
              "disc(ext,line)-disc": T(1, 1).subs(Ke, 0)*JJ/K,
              "sphere(ext,line,line)-disc-disc": T(2, 1)*(JJ**2/K**2)}
    tad = T(2, 1)/K                                        # closed self-contraction on the sphere: torus one-point
    d = {k: phidiff(t) for k, t in pieces.items()}
    total = sp.simplify(sum(d.values()) + phidiff(tad))
    divv = val(sp.diff(vf, f))[1]
    div_a = sp.simplify(sp.diff(divv, a))
    print("    (d_phi - d_x) of the one-leg O(g) integrand, by piece:")
    for k, t in d.items(): print("     ", k, ":", t)
    print("      sum :", total, "  open divergence, a-coefficient :", div_a)
    shift = sp.simplify(sp.diff(val(vf)[1], a))
    # identity after integrating q: d_xW1 - d_phiW1 = <f1> d e + d.f ; one-leg part with <q>=j/K
    f1_0 = sp.simplify(val(vf)[1].subs(a, 0).subs(q, j(x)/K))
    rhs = sp.simplify(f1_0*sp.diff(e(x), x) + div_a)
    # one-leg frame-change of the vacuum term j^2/2K: f1 (linear in a) times its x-derivative
    rhs += sp.simplify(shift*sp.diff(j(x)**2/(2*K), x))
    eta_a = sp.simplify(sp.diff(E[1], a))
    report("3d one-leg sum is fixed by the open field change and its divergence alone",
           sp.simplify(sp.expand(total + rhs - eta_a)) == 0, f"remainder {sp.simplify(sp.expand(total+rhs-eta_a))}")
    each = all(t != 0 for t in d.values())
    report("3e the pieces are separately non-zero", each)

# ---------------------------------------------------------------- 4. finite-g integral
def part4():
    """I_N(x0) = coefficient of a^N of int dphi dq e^{S_x0}, eta integrated out. Exact in g."""
    K, lam, u0, u1, u2, B, w = 1.3, 0.25, 0.5, 0.9, 0.35, 0.6, 0.7
    G = lambda y, c, s: np.exp(-(y-c)**2/(2*s*s))
    ph = np.linspace(-9, 9, 901)[:, None]; qs = np.linspace(-9, 9, 451)[None, :]
    wt = (ph[1, 0]-ph[0, 0])*(qs[0, 1]-qs[0, 0])
    def coeffs(x0, g=0.04, Ke=0.0, jac=1, fer=1, closed=True, Nmax=5, src=True):
        M = 16; R = 1.5; vals = []
        for th in range(M):
            a = R*np.exp(2j*np.pi*th/M)
            X = x0 + ph
            loc = G(ph, 0.2, 1.1); dloc = -(ph-0.2)/1.21*loc             # keeps the map one-to-one
            h = ph*loc; dh = loc + ph*dloc
            L = u0 + u1*a + u2*qs
            y = X + g*h*L; yf, yq = 1 + g*dh*L, g*h*u2
            bx = 0.8*np.cos(x0); s = h*bx; sf = dh*bx
            Q = qs + s + g*h*B*a; Qf, Qq = sf + g*dh*B*a, 1.0
            det = yf*Qq - yq*Qf; et = 1 + g*h*w*a
            Qk = Q if closed else qs                                    # control: closed field not moved
            j, e, v, A, m = 0.7*G(y, .1, 1.), G(y, -.2, .9), .5*G(y, .3, 1.2), .6*G(y, 0, 1.), .4*G(y, .5, .8)
            S = -K*Qk**2/2 + j*Q + a*e + g*(a*v*Q + lam*Q**3/6*G(y, 0, 1.5) + A*a)
            if src: S = S - Ke*a*h*0.9*np.cos(x0)*G(ph, 0, 2.)
            ferm = (1 + g*m*a)*et**(1 if fer == 1 else -1)               # int d eta of pulled-back mass
            dens = np.exp(S)*ferm*det**jac*et**(-1)                     # superjacobian det/et
            vals.append(np.sum(dens)*wt)
        c = np.fft.fft(np.array(vals))/M
        return np.array([c[n]/R**n for n in range(Nmax+1)]).real
    rel = lambda c, d, N: abs(c[N]/d[N]-1)
    c0, c1 = coeffs(0.0), coeffs(0.7)
    report("4a amplitude independent of the frame x at Ke=0, N=4,5", max(rel(c0, c1, 4), rel(c0, c1, 5)) < 1e-9,
           f"rel. diff {rel(c0,c1,4):.1e}, {rel(c0,c1,5):.1e}")
    for nm, kw in [("bosonic jacobian sign flipped", dict(jac=-1)), ("fermionic jacobian sign flipped", dict(fer=-1)),
                   ("closed field not moved", dict(closed=False))]:
        p, r = coeffs(0.0, **kw), coeffs(0.7, **kw)
        report(f"4b control caught: {nm}", rel(p, r, 4) > 1e-5, f"rel. diff N=4 {rel(p,r,4):.1e}")
    r = [rel(coeffs(0.0, Ke=k), coeffs(0.7, Ke=k), 4) for k in (1e-2, 1e-3, 1e-4)]
    report("4c off-shell residual scales as Ke", abs(r[0]/r[1]/10-1) < .05 and abs(r[1]/r[2]/10-1) < .05,
           "ratios %.3f %.3f" % (r[0]/r[1], r[1]/r[2]))

# ---------------------------------------------------------------- 5. ten-dimensional momentum integrals
def part5():
    """Stub model J=e^{-beta q^2}, translation-mode disc J'_mu=i q_mu e^{-beta' q^2}.
    b_mu = i q_mu (e^{-beta' q^2}-e^{-beta q^2})/q^2.  T_mu(p)= int d^10q/(2pi)^10 b_mu(q) J(p-q)/(p-q)^2 = i p_mu c."""
    be, bp = 1.0, 1.4
    f = lambda s: (s+be)**-4/4 - s*(s+be)**-5/5
    c_schw = -(4*np.pi)**-5*quad(f, be, bp)[0]
    om = 2*np.pi**5/24/(2*np.pi)**10                       # S^9 area over (2pi)^10
    Bf = lambda r2: (np.exp(-bp*r2)-np.exp(-be*r2))/r2
    hp = lambda r2: -np.exp(-be*r2)*(be/r2 + 1/r2**2)
    c_rad = om*quad(lambda r: r**9*(-2/10)*r*r*Bf(r*r)*hp(r*r), 0, 12)[0]
    report("5a disc-shift, sphere, disc integral: non-zero, two methods agree", abs(c_schw/c_rad-1) < 1e-7 and c_schw != 0,
           f"c = {c_schw:.6e}, {c_rad:.6e}")
    D = lambda p2: quad(lambda t: (4*np.pi*(2*be+t))**-5*np.exp(-p2*be*(be+t)/(2*be+t)), 0, np.inf)[0]
    amp = [p2*D(p2) for p2 in (1e-2, 1e-4, 1e-6)]
    report("5b int b(p,q)J(q)/q^2 finite at p^2=0, so p^2 times it vanishes", amp[2] < 1e-5*D(0) and D(0) > 0,
           f"value at p^2=0 {D(0):.3e}")
    A0, A1, A2 = Fr(-1, 32), Fr(1, 8), Fr(-77, 256)
    ok = all(Fr(N*(N-1), 2)*A0 + N*A1 + A2 == Fr(3, 256)-Fr((N-4)*(N-5), 64) for N in range(4, 12))
    report("5c Agmon (1.12): A1=1/8; disc-two-point gives 1/256 of it by momentum conservation", ok,
           f"rest needed {A1-Fr(1,256)}")
    # per pair: disc two-point 4*2 pi kappa^2 t2 over (4 pi i kappa t2)^2 = A0 * norm, norm = 16/(pi t2)
    report("5d relative-correction normalisation is 16/(pi tau_2) per unit of C1",
           abs(8*np.pi/(4j*np.pi)**2 - (-1/32)*16/np.pi) < 1e-15)

if __name__ == "__main__":
    for part in (part1, part2, part3, part4, part5):
        print("--", part.__name__); part()
    print("FAILED:", FAILS if FAILS else "none")
    raise SystemExit(bool(FAILS))
