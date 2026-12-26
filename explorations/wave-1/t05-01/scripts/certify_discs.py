"""Rigorous bounds for two uniform round discs shifted sideways (needs python-flint, ball arithmetic).

Radius 1, thickness t, clear gap g, both shifted sideways by a. All integrands below are >= 0 on k>0,
so cutting an integral off gives a safe lower bound, and we add an explicit bound for what was cut.
"""
import sys
from flint import acb, arb, ctx, fmpq

ctx.prec = 80
LO, HI = arb(1) / 100, arb(400)


def integral(fn, pieces=80):
    tot = acb(0)
    for i in range(pieces):
        # geometric pieces help with the slowly decaying oscillation
        a = LO * (HI / LO) ** (arb(i) / pieces)
        b = LO * (HI / LO) ** (arb(i + 1) / pieces)
        tot += acb.integral(lambda k, _: fn(k), a, b, rel_tol=arb(2) ** -40, abs_tol=arb(2) ** -40)
    return tot.real


def disc_G(t, g, a, direction="side"):
    t, g, a = (acb(fmpq(*q)) for q in (t, g, a))
    shape = lambda k: (2 * k.bessel_j(acb(1)) / k) ** 2
    selfz = lambda k: 2 * (k * t - 1 + (-k * t).exp()) / (k * t) ** 2
    crossz = lambda k: ((1 - (-k * t).exp()) / (k * t)) ** 2 * (-k * g).exp()
    if direction == "side":
        lat = lambda k: 1 - (k * a).bessel_j(acb(0))
        E = 2 * integral(lambda k: shape(k) * selfz(k) * lat(k))
        X = 2 * integral(lambda k: shape(k) * crossz(k) * lat(k))
        tr, ts = t.real, a.real
        # k<LO: shape<=1, selfz<=1, 1-J0(ka)<=(ka)^2/4.   k>HI: J1^2<=1/2, selfz<=2/(kt), 1-J0<=1.41
        cut_E = 2 * (ts**2 * LO**3 / 12) + 2 * (2 * 2 * arb("1.41") / (2 * tr * HI**2))
        cut_X = 2 * (ts**2 * LO**3 / 12) + 2 * (2 * arb("1.41") / (3 * tr**2 * HI**3))
        cut_X = cut_X.min(cut_E)
    else:   # planted control: shift along the joining line, a >= t, clear gap g in the closest branch
        z2 = lambda k: ((1 - (-k * t).exp()) / (k * t)) ** 2
        E = 2 * integral(lambda k: shape(k) * (selfz(k) - z2(k) * (-k * (a - t)).exp()))
        X = integral(lambda k: shape(k) * z2(k) * (-k * g).exp() * (1 - (-k * a).exp()) ** 2)
        tr = t.real
        cut_E = 2 * LO + 2 * (2 * 2 / (2 * tr * HI**2))
        cut_X = LO + 2 / (3 * tr**2 * HI**3)
    E, X = E + cut_E * arb(0.5, 0.5), X + cut_X * arb(0.5, 0.5)
    return E, X, E / X


if __name__ == "__main__":
    root2 = arb(2).sqrt()
    rows = [("claim: t=0.1 gap=0.1 shift=1 sideways", ((1, 10), (1, 10), (1, 1), "side"), "<"),
            ("thinner: t=0.05 gap=0.05 shift=1 sideways", ((1, 20), (1, 20), (1, 1), "side"), "<"),
            ("control: short shift, t=0.1 gap=0.1 shift=0.5 sideways", ((1, 10), (1, 10), (1, 2), "side"), ">"),
            ("control: thick t=1 gap=0.1 shift=1 sideways", ((1, 1), (1, 10), (1, 1), "side"), ">"),
            ("control: t=0.1 gap=0.1 shift=1 along the line", ((1, 10), (1, 10), (1, 1), "line"), ">")]
    good = True
    for name, args, want in rows:
        E, X, G = disc_G(*args)
        ok = bool(G < root2) if want == "<" else bool(G > root2)
        good &= ok
        print(f"{name}: E={E.str(6)} X={X.str(6)} G={G.str(6)}  G{want}sqrt2 certified: {ok}")
    sys.exit(0 if good else 1)
