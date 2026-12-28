"""Second referee: the gain/loss balance of Theorem B (first referee) evaluated with rigorous one-sided bounds.

Needs mpmath only. One core, well under a minute.  python certify_upper.py [c] [a]   (defaults 0.55, 0.65)

Every integral is replaced by a one-sided Riemann sum whose direction is justified by monotonicity:
 * R(b) = sup_u r(u). For u <= 2 sqrt(b), r(u) <= 0 (Pi is increasing there, so 2A <= u^2 Pi).
   On a cell [u1,u2]: A is increasing, u^2 Pi is unimodal (so its minimum is at an endpoint) and the
   denominator 2(1-(1+y)e^{-y}), y = u^2/4, is increasing. For u >= 8, r(u) <= 1/(1-17 e^{-16}).
 * Nbar(K) = K^2/sqrt2 int_0^1 g(t, K^-2) dt with g = (sqrt(C^2+mu)+|C|)^(1/2), C = mu - t(1-t).
   g is nondecreasing in mu, and on [0,1/2] it is decreasing then increasing in t, so its maximum on a
   t-cell is at an endpoint. Hence Nbar on [K1,K2] is at most K2^2/sqrt2 times an upper Riemann sum at mu = K1^-2.
   For K >= 2, Nbar(K) <= 0.64 K^2 (|C| <= 1/4), used for the far tail.
 * The loss integrand max(v/R^2, min(v,2b)), v = 1-|k|/2, is nonincreasing in |k| and in R.
 * Gaussian masses of cells are exact erf differences.
mpmath works at 30 digits; each function value is padded by 1e-20 in the safe direction.
"""
import sys
import mpmath as mp
mp.mp.dps = 30
PAD = mp.mpf("1e-20")


def R_upper(b, du=mp.mpf("0.0005")):
    b = mp.mpf(b)
    A = lambda u: mp.erf(u / mp.sqrt(8 * b)) - u / mp.sqrt(2 * mp.pi * b) * mp.exp(-u * u / (8 * b))
    u2P = lambda u: u ** 3 / (4 * b * mp.sqrt(2 * mp.pi * b)) * mp.exp(-u * u / (8 * b))
    D = lambda u: 2 * (1 - (1 + u * u / 4) * mp.exp(-u * u / 4))
    best = 1 / (1 - 17 * mp.exp(-16))                 # covers u >= 8
    u = 2 * mp.sqrt(b)                                 # r <= 0 below this
    while u < 8:
        u1, u2 = u, min(u + du, mp.mpf(8))
        num = 2 * (A(u2) + PAD) - (min(u2P(u1), u2P(u2)) - PAD)
        if num > 0:
            best = max(best, num / (D(u1) - PAD))
        u = u2
    return best


def g(t, mu):
    C = mu - t * (1 - t)
    return mp.sqrt(mp.sqrt(C * C + mu) + abs(C))


def Nbar_upper(K1, K2, nt=400):
    mu = 1 / mp.mpf(K1) ** 2
    ts = [mp.mpf(i) / (2 * nt) for i in range(nt + 1)]          # [0, 1/2], symmetric
    vals = [g(t, mu) for t in ts]
    s = sum(max(vals[i], vals[i + 1]) for i in range(nt)) / (2 * nt) * 2
    return mp.mpf(K2) ** 2 / mp.sqrt(2) * (s + PAD)


def ratio_upper(c, a, dk=mp.mpf("0.02"), kfar=None):
    c, a = mp.mpf(c), mp.mpf(a); b = 1 - a; s = 1 / (2 * c * c)
    P = lambda k1, k2: mp.erf(k2 / (s * mp.sqrt(2))) - mp.erf(k1 / (s * mp.sqrt(2)))   # P(k1 < |k| <= k2)
    R = R_upper(b)
    kfar = kfar or 2 + 12 * s
    gain, k = mp.mpf(0), mp.mpf(2)
    while k < kfar:
        k2 = k + dk * (1 + (k - 2) / 2)
        gain += a / 2 * Nbar_upper(k / a, k2 / a) * (P(k, k2) + PAD)
        k = k2
    # tail: (a/2) * 0.64 (k/a)^2 over |k| > k; E[k^2; |k|>x] = s^2 (2 z phi(z) + erfc(z/sqrt2)), z = x/s
    z = k / s
    gain += a / 2 * mp.mpf("0.64") / a ** 2 * s * s * (2 * z * mp.npdf(z) + mp.erfc(z / mp.sqrt(2)))
    loss, k = mp.mpf(0), mp.mpf(0)
    n = 2000
    for i in range(n):
        k1, k2 = 2 * mp.mpf(i) / n, 2 * mp.mpf(i + 1) / n
        v = 1 - k2 / 2
        loss += max(v / R ** 2, min(v, 2 * b)) * (P(k1, k2) - PAD)
    loss += mp.mpf(1) / 2 * max(1 / R ** 2, 2 * b) * (mp.erfc(2 / (s * mp.sqrt(2))) - PAD)
    return gain / (4 / mp.pi * loss), R, gain, loss


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "0.55"
    a = sys.argv[2] if len(sys.argv) > 2 else "0.65"
    r, R, gn, ls = ratio_upper(c, a)
    print(f"c = {c}, a = {a}: R(b) <= {mp.nstr(R, 8)}, gain <= {mp.nstr(gn, 8)}, (4/pi) loss >= {mp.nstr(4 / mp.pi * ls, 8)}")
    print(f"rigorous upper bound on gain/loss: {mp.nstr(r, 8)}  ->", "E_k S_k <= 2 for all rules (certified)" if r < 1 else "NOT certified")
