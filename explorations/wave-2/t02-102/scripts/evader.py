"""K2: positive couplings that satisfy the g2 rule at every small t < 0, with g2 = 0, and diverge at t = 0.

G_L(q) = L^p exp(-L q^2), p = (D-1)/2.  Its Fourier transform on R^(D-1) is a constant times exp(-b^2/4L),
which grows with L.  So G_L - G_L' (L > L') is positive definite, and so is its restriction to the sphere of
radius m/2, where q is the chord length.  Level n has mass m_n and couplings defined by
    A_n(t) = m_n^6 [G_{L_n}(q) - G_{L_{n-1}}(q)],   t = -q^2.
Since (2-y)/(1-y)^2 = 2 + r(y), y = q^2/m_n^2, the g2 rule telescopes:
    sum_n A_n K_1 = -2 G_{L_0}(q) + sum_n [G_{L_n} - G_{L_{n-1}}] r(y_n)      for q > 0,
while at q = 0 the same sum is 2 (L_n^p - L_0^p) -> infinity.
One spin-0 state is then added to bring the value at q -> 0 to exactly zero.

Masses are m_n = 2^(n+12) M.  All spins are used here; PROOF.md shows how to keep only even ones.
Family E1: L_n = L0 + n^2.   Even the unsubtracted sum converges for every t < 0.
Family E2: L_n = L0 + n.   Regge growth F ~ s^(2 + alpha' t), alpha' = 1/log 4.
"""
from mpmath import mp, mpf, besseli, exp, gamma, quad, linspace
mp.dps = 40
M, OFF = mpf(1), 12

def coefficients(D, m, L1, L0, Js):
    """Exact Gegenbauer coefficients of G_L1 - G_L0 on the sphere, by the plane-wave formula (up to a common factor)."""
    nu, p = mpf(D - 3) / 2, mpf(D - 1) / 2
    def c(L, J):
        x = L * m * m / 2
        return L ** p * exp(-x) * x ** (-nu) * (nu + J) * besseli(nu + J, x)
    return [c(L1, J) - c(L0, J) for J in Js]

def r(y): return (2 - y) / (1 - y) ** 2 - 2

def rule(D, q, L, nmax, L0):
    """Partial sums of the g2 rule after levels 1..nmax, including the compensating scalar at mass M."""
    p = mpf(D - 1) / 2
    G = lambda l: l ** p * exp(-l * q * q)
    scalar = L0 ** p * (2 + r(q * q / M ** 2))        # rho/m^6 = L0^p: cancels -2 G_{L0}(0)
    s, out = scalar, []
    for n in range(1, nmax + 1):
        s += (G(L(n)) - G(L(n - 1))) * (2 + r(q * q / (4 ** (n + OFF) * M ** 2)))
        out.append(s)
    return out

def unsubtracted(D, q, L, nmax):                      # sum |A_n(t)| / m_n^2
    p = mpf(D - 1) / 2
    G = lambda l: l ** p * exp(-l * q * q)
    return [abs(G(L(n)) - G(L(n - 1))) * mpf(16) ** (n + OFF) for n in range(1, nmax + 1)]

if __name__ == "__main__":
    for D in (4, 11):
        L0 = mpf(1)
        for name, L in (("E1", lambda n: L0 + n * n), ("E2", lambda n: L0 + n)):
            low = min(min(coefficients(D, mpf(2) ** n, L(n), L(n - 1), range(0, 16 * 2 ** n, max(1, 2 ** n // 4)))) for n in range(1, 5))
            assert low > 0
            print(f"D={D} {name}: couplings positive in spot checks (m = 2 to 16, spins up to 16 m; positivity holds at any m)")
            qs = [mpf(x) / 10 for x in (5, 3, 2, 1)]
            print("   -t       sum after 10, 100 levels      settled value")
            vals = []
            for q in qs:
                S = rule(D, q, L, 12000, L0)
                assert abs(S[-1] - S[-2]) < mpf(10) ** -20
                vals.append(S[-1])
                print(f"   {mp.nstr(q*q,4):7s} {mp.nstr(S[9],6):>12s} {mp.nstr(S[99],6):>12s}   {mp.nstr(S[-1],8)}")
            assert abs(vals[-1]) < abs(vals[0]) / 10 and abs(vals[-1] / qs[-1] ** 2) < 1e4
            S0 = rule(D, mpf(0), L, 1000, L0)
            print(f"   t = 0:   after 10, 100, 1000 levels: {mp.nstr(S0[9],5)}, {mp.nstr(S0[99],5)}, {mp.nstr(S0[999],5)}")
            assert S0[999] > 20 * S0[99] > 100 * S0[9]
        tail = unsubtracted(D, mpf(3) / 10, lambda n: L0 + n * n, 400)
        assert tail[-1] < mpf(10) ** -30
        tail2 = unsubtracted(D, mpf(3) / 10, lambda n: L0 + n, 400)
        assert tail2[-1] > 1
        print(f"D={D}: unsubtracted sum converges at -t = 0.09 for E1 (last term {mp.nstr(tail[-1],3)}), not for E2")
        p, Q = mpf(D - 1) / 2, mpf(1) / 2          # smeared partial sums must NOT settle, or the theorem would be wrong
        sm = [quad(lambda q: q ** (D - 3) * (1 - q / Q) ** 7 * 2 * l ** p * exp(-l * q * q), linspace(0, Q, 40)) for l in (10, 100, 1000, 10000)]
        assert all(b > 2 * a for a, b in zip(sm[1:], sm[2:]))
        print(f"D={D}: smeared partial sums keep growing: {', '.join(mp.nstr(x, 4) for x in sm)}")
    planted = min(coefficients(11, mpf(4), mpf(2), mpf(3), range(20)))
    assert planted < 0
    print("planted: levels in the wrong order give a negative coupling, caught")
    print("K2: the evader exists, so the g2 rule at each t < 0 is not enough on its own")
