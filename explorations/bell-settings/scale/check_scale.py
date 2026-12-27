"""D106 synthetic checks. Run with assertions enabled, NumPy, SciPy and mpmath."""
from itertools import combinations, product
from math import ceil, floor, isclose, log, log1p, log2, pi, sqrt

import mpmath as mp
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import logsumexp
from scipy.stats import binom

LN2 = log(2)
SIZES = (100, 1000, 10000, 100000)
I, X, Y, Z = (np.eye(2), np.array([[0, 1], [1, 0]]),
              np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))


def collisions():
    """Enumerate actual commuting spaces. Labels store x below z."""
    for n in (2, 4):
        labels = range(1, 4**n)
        orth = np.array([[(((a >> n) & b) ^ ((b >> n) & a)).bit_count() % 2 == 0
                          for b in range(4**n)] for a in range(4**n)])
        planes = sorted({tuple(sorted((a, b, a ^ b))) for a, b in combinations(labels, 2)
                         if orth[a, b]})
        spaces = [(a,) for a in labels] if n == 2 else planes
        counts = orth[1:, np.array(spaces)].all(axis=2).sum(axis=1)
        assert np.all(counts * (4**n - 1) == len(spaces) * (2**(2*n-n//2) - 1))
        print(f"n={n}: {counts[0]}/{len(spaces)} collisions for every nonzero difference")
        if n == 2:
            amplitudes(planes, orth)


def amplitudes(planes, orth):
    """Use eigenvectors, including complex ones, to test the full probability law."""
    matrices = [I, X, Z, Y]
    paulis = np.array([np.kron(*(matrices[((a >> j) & 1) + 2*((a >> (j+2)) & 1)]
                                 for j in (0, 1))) for a in range(16)])
    bases = [np.linalg.eigh(paulis[a] + 2*paulis[b])[1] for a, b, _ in planes]
    counts = np.zeros(16, dtype=int)
    for (x, ax), (y, by) in product(zip(planes, bases), repeat=2):
        if x == y or not set(x).intersection(y):
            continue
        g, = set(x).intersection(y)
        counts[g] += 1
        sa, sb = [np.diag(u.conj().T @ paulis[g] @ u).real for u in (ax, by)]
        same = np.outer(sb, sa) > 0
        # Bob uses the conjugate basis. Indices are error, Bob's answer, Alice's answer.
        prob = abs(by.T @ paulis @ ax.conj())**2 / 4
        expected = (same == orth[:, g, None, None]) / 8
        assert np.max(abs(prob - expected)) < 1e-13
    assert np.all(counts[1:] == 6)
    print(f"Checked {counts.sum()} ordered questions x 16 errors x 16 answer pairs")


def chsh():
    """Calculate the win probability from the noisy density matrix, then fit the score."""
    v = .76
    rho = np.array([[1, 0, 0, v], [0, 0, 0, 0], [0, 0, 0, 0], [v, 0, 0, 1]]) / 2
    corr = sum((-1)**(x*y) * np.trace(rho @ np.kron(a, (Z + (-1)**y*v*X)/sqrt(1+v*v)))
               for x, a in enumerate([Z, X]) for y in range(2))
    w = .5 + corr / 8
    assert isclose(w, .5 + sqrt(1+v*v)/4)
    rates = []
    for name, a in (("one coordinate, total", .75),
                    ("conditional on all-win bound, per pair", (1+sqrt(5))/4)):
        assert w > a
        rate = w*log2(w/a) + (1-w)*log2((1-w)/(1-a))
        opt = minimize_scalar(lambda t: log1p(t*a) - w*log1p(t), bounds=(0, 1),
                              method="bounded", options={"xatol": 1e-12})
        assert opt.success and isclose(rate, -opt.fun/LN2, rel_tol=1e-10)
        print(f"CHSH w={w:.12f}, a={a:.12f}, {name}: {rate:.14f} bits")
        rates.append(rate)
    return rates


def roots():
    """Check both transitions in two parametrisations."""
    roots = []
    for s in (1, 2):
        def equation(p):
            q = p**s / (p**s + (1-p)**s)
            return -q*log2(p) - (1-q)*log2(1-p) - .5

        r = brentq(equation, .01, .5, xtol=1e-15)
        z = mp.findroot(lambda p: (p*mp.sqrt(2))**(p**s) *
                        ((1-p)*mp.sqrt(2))**((1-p)**s) - 1, r)
        assert abs(r-z) < 1e-14
        roots.append(z)
    print("p_c, p_2:", *(mp.nstr(x, 16) for x in roots))
    return roots


def direct(n, p):
    """Double precision. Use CDFs for the truncated moment and sum B by weight."""
    k = np.arange(n+1)
    b = log2((1-p)/p)
    cutoff = n*(.5 + log2(1-p))/b
    h = ceil(cutoff) - 1
    w, t = binom.cdf(h, n, p), binom.sf(h, n, p)
    j = b*(cutoff*w - n*p*binom.cdf(h-1, n-1, p))
    penalty = t * (log1p(-w) if w < .5 else log(t)) / LN2 if t else 0.
    x = (cutoff-k)*b*LN2 + log1p(-2**(-n//2))
    upper = np.sum(binom.pmf(k, n, p) * np.logaddexp(0, x)) / LN2
    return max(0., j - w*log2(6) + penalty), upper


def coarsening():
    n = 1000
    no_error = mp.mpf(".95")**n
    q = no_error + (1-no_error)*(2**(2*n-n//2)-1)/(4**n-1)
    u = 2**(-n//2)
    cost = (q*mp.log(q/u) + (1-q)*(mp.log1p(-q)-mp.log1p(-u)))/mp.log(2)
    assert cost < n/2*q - mp.log1p(-u)/mp.log(2)
    print("5%, n=1000, agreement probability and flag KL upper:",
          mp.nstr(q, 12), mp.nstr(cost, 12))
    p = .12
    common = 50000 + p*log2(p) + (1-p)*log2(1-p) - log2(6)
    print(f"12%, n=100000, common flip lower: {common:.9f}")


def tilted_upper(n, p):
    """B divided by [sqrt(2)(p^2+(1-p)^2)]^n, stable even for B below 1e-300."""
    k = np.arange(n+1)
    q = p*p/(p*p + (1-p)**2)
    x = k*log(p) + (n-k)*log1p(-p) + n*LN2/2 + log1p(-2**(-n//2))
    # log(1+exp(x))/exp(x) tends to one on the left.
    x = np.maximum(x, -40.)
    ratio = np.logaddexp(0, x)*np.exp(-x)
    return (1-2**(-n//2))*np.sum(binom.pmf(k, n, q)*ratio)/LN2


def log_list_bound(n, p):
    """Sum the small left tail directly in log space."""
    b = log2((1-p)/p)
    k = floor(n*(.5 + log2(1-p))/b) - ceil(log2(12)/b)
    log_r = logsumexp(binom.logpmf(np.arange(k+1), n, p))
    r = np.exp(log_r)
    # Evaluate KL divided by r, including its continuous limit as r -> 0.
    ratio = 1 - .5/LN2 if r == 0 else 1 + (1-r)*(log1p(-r)-log1p(-r/2))/(r*LN2)
    return log_r + log(ratio)


def recurrence(n, p):
    """Independent arbitrary-precision sum with no factorials or binomial library."""
    odds = p/(1-p)
    mass = (1-p)**n
    v = mass * (2**(n//2)-1)
    log_weight = n*(mp.log(1-p) + mp.log(2)/2)
    step = mp.log(odds)
    cutoff = -log_weight/step
    last = int(mp.floor(cutoff) - mp.ceil(mp.log(12)/(-step)))
    heavy = light = moment = upper = accepted = rejected = 0
    for k in range(n+1):
        if k <= last:
            accepted += mass
        else:
            rejected += mass
        if log_weight > 0:
            heavy += mass
            moment += mass*log_weight
        else:
            light += mass
        upper += mass*mp.log1p(v)
        mass *= odds*(n-k)/(k+1)
        log_weight += step
        v *= odds
    assert abs(heavy+light-1) < mp.mpf("1e-38")
    correction = light*(mp.log1p(-heavy) if heavy < .5 else mp.log(light))
    lower = max(0, (moment - heavy*mp.log(6) + correction)/mp.log(2))
    r = accepted
    log_tail = mp.log1p(-r) if r < .5 else mp.log(rejected)
    test = r + rejected*(log_tail - mp.log1p(-r/2))/mp.log(2)
    assert 0 < test <= upper/mp.log(2)
    return lower, upper/mp.log(2), test


def run():
    collisions()
    coarsening()
    single, rate = chsh()
    pc, p2 = roots()
    c = log2((1-float(pc))/float(pc))*sqrt(float(pc*(1-pc))/(2*pi))
    print(f"Critical coefficient {c:.12f}")
    for p in (mp.mpf(".05"), pc, mp.mpf(".12")):
        print(f"p={float(p):.12f}  n, heavy lower, B, list lower, conditional CHSH (12% only)")
        for n in SIZES:
            low, high, test = recurrence(n, p)
            for ref, value in zip((low, high), direct(n, float(p))):
                assert isclose(ref, value, rel_tol=3e-9), (n, p, ref, value)
            print(n, *(mp.nstr(z, 12) for z in (low, high, test)),
                  f"{n*rate:.12g}" if p == mp.mpf(".12") else "")
            if p == pc:
                assert low/sqrt(n) < c < high/sqrt(n)
            if p == mp.mpf(".12"):
                q = (.5 + mp.log(1-p, 2))/mp.log((1-p)/p, 2)
                d = q*mp.log(q/p, 2) + (1-q)*mp.log((1-q)/(1-p), 2)
                scale = mp.sqrt(n)*2**(n*d)
                print("  d, scaled lower and B:", *(mp.nstr(z, 10) for z in (d, low*scale, high*scale)))

    # Separate random-subset estimate in SUBSET.md. Check the numerical premises.
    subset = .006*log2(.807/.79)
    assert .5+sqrt(1+.76**2)/4 > .813 and .5*sqrt(.006/.994) < .04
    assert log(2/.79) < 1 and subset > .000184
    print(f"Proposed subset bound per pair: {subset:.14f}")
    scan = [(n, direct(n, .12)[1]) for n in range(2, 10202, 2)]
    for name, bound, expected in (("one coordinate", lambda n: single, 10156),
                                  ("conditional", lambda n: n*rate, 4036),
                                  ("proposed subset", lambda n: n*subset, 3482)):
        first = next(n for n, upper in scan if upper < bound(n))
        assert first == expected
        for n in (first-2, first):
            high = recurrence(n, mp.mpf(".12"))[1]
            assert (high < bound(n)) == (n == first)
            print(f"n={n}: B={float(high):.12f}, CHSH ({name})={bound(n):.12f}")

    for p in (p2, mp.mpf(".24")):
        base = mp.sqrt(2)*(p*p + (1-p)**2)
        print(f"p={float(p):.12f}  n, B/base^n, sqrt(n) list lower/base^n")
        for n in SIZES:
            _, high, test = recurrence(n, p)
            scaled = high/base**n
            assert isclose(scaled, tilted_upper(n, float(p)), rel_tol=1e-10)
            assert abs(mp.log(test)-log_list_bound(n, float(p))) < 1e-8
            print(n, mp.nstr(scaled, 11), mp.nstr(mp.sqrt(n)*test/base**n, 11))


if __name__ == "__main__":
    with mp.workdps(55):
        run()
