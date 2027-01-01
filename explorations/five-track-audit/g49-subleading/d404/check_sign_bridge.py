"""Exact algebra checks for sign-bridge.md. Run with Python 3 and SymPy.

OpenAI Codex, 1 January 2027. No full-amplitude target is supplied here.
The physical inputs are the ordered vertices, prescribed statistical trace
and surface normalisations described in the note.
"""
import sympy as sp

I, pi = sp.I, sp.pi
x, y, z, b, q, L, a, t = sp.symbols("x y z b q L a t", positive=True)
T, g, gc, m = sp.symbols("T g g_c m", positive=True)


def equal(lhs, rhs):
    delta = sp.cancel(lhs - rhs)
    assert delta == 0 or sp.simplify(delta) == 0, (lhs, rhs, delta)


def odd_pairs(fields, contractions):
    """Koszul sign for the given Wick contractions of odd operators."""
    remaining = list(fields)
    sign = 1
    for left, right in contractions:
        i, j = remaining.index(left), remaining.index(right)
        assert i < j
        sign *= (-1) ** (j - i - 1)
        remaining.pop(j)
        remaining.pop(i)
    return sign, remaining


def ghost(p, r, s):
    return (p - r) * (p - s) * (r - s)


def kinetic():
    # BRST residue, with e^{+/-2phi} even.
    sign, tail = odd_pairs(
        ["eta", "deta", "b", "c", "dc", "dxi"],
        [("b", "dc"), ("deta", "dxi")],
    )
    assert tail == ["eta", "c"]
    d_bc = sp.diff(1 / (z - y), y).subs(y, 0)
    d_super = sp.diff(1 / (z - y), z, y).subs(y, 0)
    residue = sp.residue(-sign * z**4 * d_bc * d_super, z, 0)
    equal(residue, 2)

    # BPZ, raw <ccc exp(-2phi)>=G, before rephasing the open fields.
    G = ghost(x, y, z)
    ku = residue * G.diff(y).subs({y: x, z: 0}) * (1 / x).diff(x)
    kw = G.diff(y).subs({y: 0, z: 0}) * (-1 / x**2)
    equal(ku, 2)
    equal(kw, -1)
    # B (6.32-34) in a basis U_B=U/2 and vacuum coefficient -K.
    K = sp.Symbol("K", nonzero=True)
    equal(-1 / ((-K) * ku / 4), 2 / K)
    print("Raw BPZ coefficients U and W (per L0):", ku, kw)
    return -1 / ku, -1 / kw


def disc():
    G = ghost(x, y, z)
    # Real NSNS one-point function per unit polarisation trace.
    cminus = (G.diff(x).subs({x: I, y: I, z: -I})
              - G.diff(x).subs({x: -I, y: I, z: -I})) / 2
    equal((-1) * cminus * (-1 / (2 * I)**2), 1)
    # B_y^A is the positive puncture displacement at iy.
    by = I * (ghost(I, -I, -I * y) + ghost(I, -I, I * y))
    equal(by, -4 * (1 - y**2))
    # Holomorphic CO coupling to U. Scalar includes i/sqrt(2) and tr e.
    bc = G.diff(z).subs({x: -I, y: 0, z: 0})
    bU = 2 * I * bc * (1 / I**2) * (2 * I) / (2 * I)
    equal(bU, -2 * I)
    # X W, literal W = c exp(-phi) psi in A.11. Move c to the left
    # through exp(phi) and psi; move exp(-phi) through psi. The p.psi
    # term has the same interchange, even when the fermions do not pair.
    factors = ["plus", "psi", "c", "minus", "external"]
    order = ["c", "plus", "minus", "psi", "external"]
    inversions = sum(order.index(m1) > order.index(m2)
                     for j, m2 in enumerate(factors) for m1 in factors[:j])
    xm = (-1)**inversions
    xg, _ = odd_pairs(["b", "eta", "c", "minus", "psi"], [("b", "c")])
    equal(xm, -1)
    equal(xg, -1)
    # Physical NSNS CO coupling to W per p^mu. Dirichlet reflection and
    # sending the odd second exponential past three fermions cancel.
    bW = (xm * sp.sqrt(2) / 2 * sp.sqrt(8) * ghost(0, I, -I)
          / ((-I) * (2 * I) * I))
    equal(bW, -2)
    rr = (-I) * ghost(0, I, -I) * (-16 / sp.sqrt(32)) * (
        -1 / (sp.sqrt(2) * (-I) * I * (2*I)))
    equal(rr, -2*I)
    equal(rr/bW, I)
    # Both open phases, using B_y B_x W in each case. The integrated
    # translation current comes from the poles in the upper half-plane.
    p, k, D2 = sp.symbols("p k D_2")
    current = (p/(x-I) - p/(x+I) + k/(x-I*y) - k/(x+I*y))/sp.sqrt(2)
    P = I*(p+k)
    integral = 2*pi*I*sum(sp.residue(current, x, pole) for pole in [I, I*y])
    delta_tau = (rr + I*bW)/sp.sqrt(2)
    for phase in (1, -1):
        co_ip = phase*delta_tau/I
        cco = phase*xm*integral*D2
        equal(cco/co_ip, pi*P*D2/2)
    print("Raw RR/W coupling and rephasing invariant CCO/CO check:", rr, "pass")
    print("Raw CO values for delta-tau/U and real dilaton/W:", bU, bW)
    return bU, bW


def pinching(pu, pw):
    h = 1 + b**2
    # The two inverse charts of (2.86) have equal linear coefficients.
    f = sp.Function("f")(b)
    for s in (-1, 1):
        chart = a * L * (z - s * b) / (1 + s*b*z + s*L*f*(z - s*b))
        velocity = sp.cancel(-chart.diff(b) / chart.diff(z))
        equal(velocity.subs(z, s*b), s)
        equal(velocity.diff(z).subs(z, s*b), 2*b/h)
    equal((2*b/(1-b**2)).diff(b), 2*h/(1-b**2)**2)

    # B acts on c dc with v dc - v' c. Crossing c dc is even.
    G = ghost(x, y, z)
    s = 2 * b / h
    bc_U = (
        (-G.diff(x, z) - s * G.diff(z)).subs({x: -b, y: b, z: b})
        + (G.diff(y, z) - s * G.diff(y)).subs({x: -b, y: -b, z: b})
    )
    equal(bc_U, 8*b*(b**2 - 1)/h)
    # Both possible pairings of dxi(-b),dxi(b),eta(i),eta(-i).
    block_U = 0
    for r, l in (("i", "-i"), ("-i", "i")):
        sg, _ = odd_pairs(["L", "R", "i", "-i"], [("L", r), ("R", l)])
        loc = {"i": I, "-i": -I}
        block_U += sg / ((-b-loc[r])**2 * (b-loc[l])**2)
    aU = sp.cancel(bc_U * block_U * h**4 / (32*I*b**4))
    equal(aU, 2 * (1-b*b)**2 / (b*b*h))

    matter_closed = (2*I) * (-1) / (2*I)**2
    bc_W = -ghost(b, I, -I) - ghost(-b, I, -I)
    aW = sp.cancel(bc_W * (-1/(4*b**2)) * matter_closed)
    equal(aW, -h/(2*b**2))
    u = 2*sp.atan(b)
    du_db = u.diff(b)
    sin_u, cot_u = 2*b/h, (1-b*b)/(2*b)
    # dt wedge du = (du/d beta)/(2 pi q) d beta wedge dq.
    graph = sp.log((a*L*sin_u)**2/q) / (2*pi)
    jac = sp.Matrix([graph, u]).jacobian([b, q]).det()
    equal(jac, du_db/(2*pi*q))
    dt_du = sp.cancel(graph.diff(b)/du_db)
    equal(dt_du, cot_u/pi)

    aux = sp.cancel(pu * aU / (2*du_db))
    equal(aux, -cot_u**2)
    sewn_NS = 8 * 2*pi * pw * aW / (2*du_db)
    bt_c = (-2*pi)*(-I)
    bt_bu = (-2*pi)*(I-(-I))
    NS_horizontal = -16 * bt_bu * matter_closed / (4*sin_u**2)
    equal(sewn_NS, NS_horizontal)
    # One odd interchange between Delta and c.
    sign, rem = odd_pairs(["Bt", "Delta", "c", "eta"], [("Bt", "c")])
    assert rem == ["Delta", "eta"]
    ft = sign * (2*I) * bt_c * 16 * (-cot_u/2) / 4
    equal(ft.diff(b)/du_db, -NS_horizontal)
    wall = sp.cancel(ft*dt_du)
    equal(wall, 8*aux)
    print("Raw R/auxiliary density ratio:", sp.cancel(wall/aux))
    return aux, wall


def units(bU, bW, pu, pw, aux, wall):
    # r = eta_c^(1/4) kept formal to avoid fractional-power branch issues.
    r = sp.Symbol("r", nonzero=True)
    K = g*T/(2*r**2)
    CD, eta = 2*pi**2*T, I/(2*pi)
    gamma = sp.solve(-x*T/2 - CD*gc/(2*pi), x, check=False)[0]
    equal(gamma, -2*pi*gc)
    v = gamma/g
    cc = g*v**2*r**2*K
    co = v*sp.sqrt(g)*r*K
    coo = -gamma*r**4*K
    ann_C = gamma*r**4
    ann_O = sp.sqrt(g)*r**3
    equal(cc, CD*gc**2)
    equal((co*bU)**2 * pu/(-K)/cc, -2)
    equal((co*bW)**2 * pw/(-K)/cc, -4)
    equal(co*pu/(-K)*ann_O/ann_C, sp.Rational(1, 2))
    equal(coo/(-K), ann_C)
    equal(g**sp.Rational(3, 2)*v**2*r**5*K/co, ann_C)
    multiplier = ann_C.subs(r**4, eta)
    equal(multiplier, -I*gc)
    equal(multiplier*wall/(I*gc), -8*aux)
    # Traceless constant metric. Keep m nonzero before differentiating.
    raw_metric = sp.Rational(16, 4)*(-4*pi*I)*(-2*m)*sp.exp(-2*pi*t*m)
    R_trace = -8*sp.exp(-2*pi*t*m)/(2*t)
    dmetric = R_trace.diff(m)*(-2*gamma*m)
    equal(pi*multiplier*raw_metric, dmetric)
    print("Disc factor, annulus multiplier, metric check:",
          sp.simplify(cc), multiplier, "pass")
    # The following additional test uses the RR/NS ratio in (1.46).
    A = (I*sp.sqrt(2)/pi + I*sp.sqrt(2)/pi)/sp.sqrt(2)
    equal(A*I, -2/pi)


if __name__ == "__main__":
    pu, pw = kinetic()
    bU, bW = disc()
    aux, wall = pinching(pu, pw)
    units(bU, bW, pu, pw, aux, wall)
