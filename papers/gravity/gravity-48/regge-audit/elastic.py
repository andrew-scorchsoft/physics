from amplitudes import *
import sympy as sy

Q, g, dg, h, dh, F = action()
s, t, y, dm, sp = sy.symbols("s t y dm sp")
X, B, RR, dd, CC = sy.symbols("x b R d C")
tot = defaultdict(lambda: 0)
for m, v in F.terms():
    a, j, e, u, i, k, l, w, r, d, c = map(int, m)
    if i + l != 4 or k + w != 4 or i > 2 or k > 2:
        continue
    assert not e and not u
    if a >= 8:
        tot[i, k, a] += int(v) * B**j * RR**r * dd**d * CC**c


def conv(v):
    return sy.factor(
        sy.expand(v)
        .subs({CC: sp / (1 - y * y) * 4 + 4 * RR * dd})
        .expand()
        .subs(
            {RR: 2 * y / sy.sqrt(1 - y * y), dd: 2 * dm / sy.sqrt(1 - y * y), B: -t / 4}
        )
        * 2
        * (1 - y * y)
    )


den = sy.Poly(
    sum(int(v) * X ** int(m[0]) * B ** int(m[1]) for m, v in (dg * dh).terms()), X
)
for i in range(3):
    for k in range(i, 3):
        norm = [4, 16, 24][i] * [4, 16, 24][k] * 384
        a3, a2, a1 = sy.symbols("a3 a2 a1")
        u = sy.Poly(
            sum(v * X**a for (n, j, a), v in tot.items() if (n, j) == (i, k)), X
        )
        ans = []
        for n in [3, 2, 1]:
            coeff = sy.cancel(u.nth(8 + n) / den.LC() / 4**n)
            u -= sy.Poly(
                (4 * (1 + X) - 2 * B - 2) ** n * coeff * X**4 * den.as_expr(), X
            )
            ans.append((-1) ** (i + k) * conv(coeff / norm))
        print(2 - i, 2 - k, "a3, a2 (centred)", ans[0], ans[1])
        print(
            "equal, beta2=1/2, t=-1, s^2 and s",
            *[
                sy.factor(v.subs({dm: 0, y: 0, sp: 0, t: -1}))
                for v in [ans[1], ans[2] - 5 * ans[1]]
            ]
        )
        # Check the six elastic coefficients in the conventions of the note
        poles = [y, (2 * y + dm) / 4, (y + dm) / 2]
        local = {
            (0, 0): 0,
            (0, 1): 0,
            (0, 2): (1 - y * dm) / 6,
            (1, 1): sy.Rational(1, 4) - dm**2 / 12 - sp / 16 + t * dm**2 / 64,
            (1, 2): sy.Rational(1, 3)
            - dm**2 / 16
            - y * dm / 24
            - sp / 12
            + t * (4 + dm**2 - 4 * sp) / 96,
            (2, 2): sy.Rational(7, 18)
            - 5 * dm**2 / 18
            - sp / 9
            + t * (3 + 3 * dm**2 + 2 * y * dm - 8 * sp) / 72,
        }
        assert ans[0] == (-(dm**2) / 96 if i == k == 1 else 0)
        assert (
            sy.cancel(
                ans[1]
                - poles[i] * poles[k] / (1 - t)
                + (1 - y**2) / (4 * t)
                - local[i, k]
            )
            == 0
        )
print("All six elastic a2 and a3 checks passed.")
# Finite-s countercheck for helicity +2,+2 -> +2,+2
N = sum(
    int(v) * X ** int(m[0]) * B ** int(m[1])
    for m, v in F.terms()
    if m[4:] == (0, 0, 4, 4, 0, 0, 0)
)
M = sy.factor(
    (N * 2 / (16 * 384 * X**4 * den.as_expr())).subs(
        {X: s / 4 - 1, B: sy.Rational(1, 4)}
    )
)
print("22 at t=-1, equal scales, beta1=beta3=0", M)
print("slope at 100", sy.N((s * M.diff(s) / M).subs(s, 100)))
