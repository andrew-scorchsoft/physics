"""Mellin moments of cells and finite Bessel series. High precision, non-interval."""

import mpmath as m

m.mp.dps = 52
f = m.mpf
c = m.pi / 24
rules = [
    (
        "1 -11.162625 34.121125 -54.2645 47.01 -16.704",
        "0.342854607053",
        "0.387406260006",
    ),
    (
        "1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331",
        "0.307839091110",
        "0.344833450161",
    ),
]


def moments(x):
    if x == 0:
        return m.matrix([0] * 4)
    return m.matrix([2 * m.sqrt(x), x, x * (m.log(x) - 1), 2 * x * m.sqrt(x) / 3])


blocks = [(f(x), f(y)) for x, y in [("0", ".05"), (".2", ".5"), ("1", "2"), ("5", "8")]]
A = m.matrix([(moments(y) - moments(x)).T.tolist()[0] for x, y in blocks]).T
for N in [100, 200]:
    v = [f(i) / N for i in range(1, 60 * N + 1)]
    z = [m.sqrt(t / c) for t in v]
    L = [m.log(t) / 2 for t in z]
    for raw, r, i in rules:
        a = list(map(f, raw.split()))
        B = 3 * m.fsum(x * m.harmonic(j) for j, x in enumerate(a))
        b = [x / m.factorial(j) / B for j, x in enumerate(a)][::-1]
        levels = [m.exp(-t) * m.polyval(b, t) for t in (u - f(".5") / N for u in v)]
        # ∫s^(2n-1)g and log-weighted version
        w = [x - y for x, y in zip(levels, levels[1:] + [0])]
        vals = []
        for n in range(1, 23):
            w = [x * y for x, y in zip(w, z)]
            t = m.fsum(w) / (2 * n)
            vals.append((t, (m.fdot(w, L) - t) / (2 * n)))
        U, V = vals[1]
        defect = m.matrix(
            [
                4 * m.sqrt(c) * vals[0][0],
                4 * c * U,
                4 * c * (m.log(c) * U + 4 * V) - f(1) / 3,
                4 * c * m.sqrt(c) * vals[2][0],
            ]
        )
        d = m.lu_solve(A, -defect)
        corr = []
        for n, (M, H) in enumerate(vals, 1):
            for (l, h), x in zip(blocks, d):
                for e, y in [(l, -x), (h, x)]:
                    if not e:
                        continue
                    s = (e / c) ** f(".25")
                    t = y * s ** (2 * n) / (2 * n)
                    M += t
                    H += t * (m.log(s) - f(1) / (2 * n))
            corr.append((M, H))

        def D(q, p, n):
            ans = 1 - 4 * m.pi * p[0][0] / q**2
            for j, (M, H) in enumerate(p[1 : n + 2]):
                ans -= (
                    2
                    * m.pi
                    * (q * q / 4) ** j
                    / (m.factorial(j) * m.factorial(j + 1))
                    * (H + M * (m.log(q / 2) - (m.psi(0, j + 1) + m.psi(0, j + 2)) / 2))
                )
            return ans

        print(
            len(a),
            1 / N,
            "max correction",
            m.nstr(max(map(abs, d)), 18),
            "kappa",
            m.nstr(-m.pi * corr[2][1] / 4, 18),
        )
        for q in [m.mpc(r, i), m.mpc(0, ".08"), m.mpc("1e-7", 0)]:
            print(
                q,
                *[m.nstr(abs(D(q, p, 20)), 19) for p in [vals, corr]],
                "max 14-to-20 change",
                m.nstr(max(abs(D(q, p, 20) - D(q, p, 14)) for p in [vals, corr]), 5),
            )

        assert -m.pi * corr[2][1] / 4 > 0
        assert all(
            abs(D(q, p, 20) - D(q, p, 14)) < m.mpf("1e-24")
            for p in (vals, corr)
            for q in (m.mpc(r, i), m.mpc(0, ".08"))
        )
