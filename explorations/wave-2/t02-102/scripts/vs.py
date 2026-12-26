"""K3: recover published string numbers from the same sum rules (10D, alpha' = 4 units, m^2 = n).

F = Gamma(-s)Gamma(-t)Gamma(-u)/(Gamma(1+s)Gamma(1+t)Gamma(1+u)) up to sign = 1/(stu) + 2 zeta(3) + zeta(5)(s^2+t^2+u^2) + ...
Residue at s = n:  A_n(t) = [(t+1)...(t+n-1)/(n-1)!]^2 / n^2 >= 0 at t = 0.
Rule k:  f_k(t) = sum_n A_n(t) (2n+t)/(n(n+t))^(k+1) = coefficient of [s(s+t)]^k in F.
"""
from mpmath import mp, mpf, gamma, zeta, nsum, inf, rgamma, sqrt
mp.dps = 25

def F(s, t):
    u = -s - t
    return gamma(1 - s) * gamma(1 - t) * gamma(1 - u) * rgamma(1 + s) * rgamma(1 + t) * rgamma(1 + u) / (s * t * u)

def massive(w, t):                       # F minus its massless pole, as a function of w = s(s+t)
    s = (-t + sqrt(t * t + 4 * w)) / 2
    return F(s, t) + 1 / (t * w)

def low(k, t):
    mp.dps = 60                          # the pole cancels against a difference quotient
    h = mpf(10) ** -10
    f0 = (massive(h, t) + massive(-h, t)) / 2
    out = f0 if k == 0 else (massive(h, t) - massive(-h, t)) / (2 * h)
    mp.dps = 25
    return out

def high(k, t):
    A = lambda n: (gamma(t + n) * rgamma(t + 1) / gamma(n)) ** 2 / n ** 2
    return nsum(lambda n: A(n) * (2 * n + t) / (n * (n + t)) ** (k + 1), [1, inf], method='euler-maclaurin')

if __name__ == "__main__":
    assert abs(high(0, mpf(0)) - 2 * zeta(3)) < mpf(10) ** -15
    assert abs(high(1, mpf(0)) - 2 * zeta(5)) < mpf(10) ** -15
    print("g0 = 2 zeta(3) and g2 = zeta(5) recovered at t = 0")
    for t in (mpf(-1) / 10, mpf(-1) / 2):
        for k in (0, 1):
            l, h = low(k, t), high(k, t)
            assert abs(l - h) < mpf(10) ** -9, (k, t, l, h)
            print(f"t = {mp.nstr(t, 3)}, rule k={k}: low energy {mp.nstr(l, 12)}, sum over states {mp.nstr(h, 12)}")
    assert abs(low(1, mpf(-1) / 2) - 1.01 * high(1, mpf(-1) / 2)) > mpf(10) ** -3
    print("K3 passed (a planted 1% error is seen)")
