"""Does 'less precise is bigger' need any bias? Simulate honest Gaussian results
whose error bars scale with the value they happened to get (value^k)."""
from pdg_tests import *
rng = np.random.default_rng(SEED + 5); g = load("open")
g = {k: v for k, v in g.items() if (v[0]["type"] or "").startswith("B") and all(r["x"] > 0 for r in v)}
def stat(g): P = Pulls(g); return np.mean(cz(P) * rank_in(P, P.rel))
print("real", round(stat(g), 3))
for k in (0, .5, 1):
    T = []
    for _ in range(40):
        h = {}
        for q, v in g.items():
            m, _s = wmean(np.array([r["x"] for r in v]), np.array([(r["ep"] + abs(r["en"])) / 2 for r in v])); h[q] = []
            for r in v:
                s = (r["ep"] + abs(r["en"])) / 2 * (m / r["x"])**k          # error it would have quoted at the average
                s = min(s, m); x = m + s * rng.standard_normal()
                if x <= .05 * m: x = .05 * m
                e = s * (x / m)**k; h[q].append(dict(r, x=x, ep=e, en=e))
        T.append(stat(h))
    print("error ~ value^%.1f" % k, "gives", round(np.mean(T), 3), "+-", round(np.std(T), 3))
