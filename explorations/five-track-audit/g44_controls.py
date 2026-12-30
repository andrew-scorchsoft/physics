"""Test two tempting extrapolations. Numerical illustrations only."""

import mpmath as m

m.mp.dps = 44
c = m.pi / 24
for raw in [
    "1 -11.162625 34.121125 -54.2645 47.01 -16.704",
    "1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331",
]:
    a = list(map(m.mpf, raw.split()))
    B = 3 * m.fsum(x * m.harmonic(j) for j, x in enumerate(a))
    print(
        len(a),
        "M1 weight tail beyond fixed 60",
        m.nstr(
            m.fsum(
                x * m.gammainc(j + m.mpf(".5"), 60, m.inf) / m.factorial(j)
                for j, x in enumerate(a)
            )
            / B,
            15,
        ),
    )


# With 5 positive intervals, solve all 4 moments AND F(1)=1 by matching the last row.
def H(t):
    t = m.mpf(t)
    s = (t / c) ** m.mpf(".25")
    return m.matrix(
        [
            2 * m.sqrt(t),
            t,
            t * (m.log(t) - 1) if t else 0,
            2 * t * m.sqrt(t) / 3,
            4 * m.pi * (2 - s * s * m.besselk(2, s)) if t else 0,
        ]
    )


blocks = [("0", ".05"), (".2", ".5"), ("1", "2"), ("5", "8"), ("10", "14")]
A = m.matrix([(H(h) - H(l)).T.tolist()[0] for l, h in blocks]).T
y = m.matrix([0, 0, m.mpf(1) / 3, 0, 1])
x = m.lu_solve(A, y)
print(
    "det", m.nstr(m.det(A), 16), "levels", m.nstr(x, 18), "residual", m.norm(A * x - y)
)

assert m.norm(A * x - y) < m.mpf("1e-35")
