"""D45 synthetic checks. Run with Python 3.10+. Only the standard library."""
from itertools import product
from math import isclose, log2, sqrt

B = range(2)
pairs = list(product(B, repeat=2))
tables = list(product(B, repeat=4))
eps = 1e-10


def kl(p, q):
    return sum(x * log2(x / y) for x, y in zip(p, q) if x)


def entropy(p):
    return -sum(x * log2(x) for x in p if x)


def chsh(fail):
    # Settings and outcomes both in lexicographic order.
    return [[(f if (a ^ b) != x * y else 1 - f) / 2 for a, b in pairs]
            for (x, y), f in zip(pairs, fail)]


def cost(mu, p, q):
    return sum(w * kl(a, b) for w, a, b in zip(mu, p, q) if w)


def certificate(mu, f):
    """Enclose optimum by a local mixture and a dual test on all 16 vertices."""
    p = chsh([f] * 4)
    if not all(mu):
        # Each single-loss pattern is classical. Put surplus loss on an unseen row.
        losses = [f] * 4
        losses[mu.index(0)] += 1 - 4 * f
    else:
        # Minimise the weighted binary KL among single-loss mixtures by
        # solving w*(l-f)/(l*(1-l)) = t. The dual check below certifies
        # optimality against every local distribution, independently of this ansatz.
        def loss(w, t):
            return (t - w + sqrt((w - t)**2 + 4 * t * w * f)) / (2 * t)

        lo, hi = 0., 1.
        for _ in range(80):
            t = (lo + hi) / 2
            if sum(loss(w, t) for w in mu) < 1:
                lo = t
            else:
                hi = t
        losses = [loss(w, hi) for w in mu]
        losses = [l / sum(losses) for l in losses]
    assert min(losses) > 0 and abs(sum(losses) - 1) < eps
    # Explicit mixture. Each single-loss pattern has two complementary strategies.
    q = [[0.] * 4 for _ in pairs]
    values = []
    for v in tables:
        missed = [i for i, (x, y) in enumerate(pairs) if v[x] ^ v[2+y] != x*y]
        if len(missed) == 1:
            for i, (x, y) in enumerate(pairs):
                q[i][2*v[x] + v[2+y]] += losses[missed[0]] / 2
    for row, ref in zip(q, chsh(losses)):
        assert all(abs(a-b) < eps for a, b in zip(row, ref))
    for v in tables:
        values.append(sum(mu[i] * p[i][k] / q[i][k]
                          for i, (x, y) in enumerate(pairs)
                          for k in [2*v[x] + v[2+y]] if mu[i]))
    # For every local Q, Jensen gives D(p||q) - D(p||Q) <= log2 max(values).
    upper = cost(mu, p, q)
    lower = upper - log2(max(values))
    assert upper - eps < lower < upper + eps
    return p, upper


def guess_check(mu, p, swap):
    # Enumerate the table without using the mixture formula.
    def row(i, j):
        return 2*j+i if swap else 2*i+j

    marginal = [sum(mu[row(i, j)] for j in B) for i in B]
    h = entropy(mu) - entropy(marginal)
    total = 0.
    for i, j in pairs:
        n = row(i, j)
        if not mu[n]:
            continue
        q = [0.] * 4
        for b0, b1 in pairs:
            shared = (b0, b1)
            for z, a in pairs:
                t = mu[row(i, z)] / marginal[i]
                # Marginals of this family are uniform, including for noisy inputs.
                cond = 2 * p[row(i, z)][row(a, shared[z])]
                q[row(a, shared[j])] += t * cond / 4
        t = mu[n] / marginal[i]
        assert all(abs(b - (t*a + (1-t)/4)) < eps for a, b in zip(p[n], q))
        total += mu[n] * kl(p[n], q)
    assert total <= -log2(.5 + .5 * 2**(-h)) + eps
    return h, total


def run(name, mu, visibility):
    # Singlet-equivalent CHSH measurements on a Bell state mixed with white noise.
    # Both reduced entropies are one, also for the noisy state.
    f = (1 - visibility / sqrt(2)) / 2
    p, evidence = certificate(mu, f)
    px = [sum(mu[2*x+y] for y in B) for x in B]
    py = [sum(mu[2*x+y] for x in B) for y in B]
    shared = entropy(px) + entropy(py) - entropy(mu)
    m = cost(mu, p, [[.25]*4]*4)
    # Orthogonal Bob axes give a fair bit after switching bases.
    # Keeping the pre-measured outcome gives the true statistics when z=y.
    q = [[py[y]*v + (1-py[y])/4 for v in p[i]] for i, (x, y) in enumerate(pairs)]
    advance = cost(mu, p, q)
    assert evidence <= min(m, advance) + eps
    assert advance <= 1 - m + shared + eps
    assert 2*evidence <= 1 + shared + eps
    bound = log2(1 / (2**(1-evidence) - 1))
    for swap in [False, True]:
        h, guess_cost = guess_check(mu, p, swap)
        assert evidence <= guess_cost + eps and h + eps >= bound
    if mu == [.25]*4:
        assert isclose(evidence, kl([f, 1-f], [.25, .75]), abs_tol=eps)
    if not all(mu):
        assert abs(evidence) < eps
    print(f"{name:12} {visibility:.2f}    {evidence:.8f}    {shared:.8f}")
    return evidence


def nonuniform_test():
    # A 3-setting pure-state test with equal and mutually unbiased bases.
    # Tests the change of measure where I_xz varies sharply with z.
    mu = [[.4, 0., .1], [.02, .28, 0.], [.04, .01, .15]]
    weights = [sum(col) for col in zip(*mu)]
    info = m = advance = 0.
    for x, row in enumerate(mu):
        info += sum(row)*kl([v/sum(row) for v in row], weights)
        m += row[x]
        # On matching axes the outcome parity is deterministic, otherwise uniform.
        advance += row[x]*(-log2((1 + weights[x])/2))
    assert advance > 1 - m  # Ignoring setting dependence fails for this local model.
    assert advance <= 1 - m + info + eps


if __name__ == "__main__":
    print("law          vis.    evidence      shared bits")
    laws = {"uniform": [.25]*4, "product": [.12, .28, .18, .42],
            "correlated": [.32, .18, .18, .32], "skew": [.97, .01, .01, .01],
            "matched": [.6, 0., 0., .4], "one setting": [1., 0., 0., 0.]}
    for visibility in [1., .85]:
        for name, law in laws.items():
            run(name, law, visibility)
    nonuniform_test()
    print("Local models, all 16 vertices, entropy inequalities and negative control passed.")
