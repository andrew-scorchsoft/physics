"""One run on the hidden half, plus the declared second check (papers that also
appear in the open half removed)."""
from claims import *
for r in run("hidden"): print(r[0], r[1], "| n", r[2], "| value %.3f | one-sided p %.2g | x5 %.2g" % (r[3], r[4], min(1, 5 * r[4])))
rng = np.random.default_rng(SEED + 10); g, op = load("hidden"), load("open"); docs = {r["doc"] for v in op.values() for r in v}
R = [r for r in newcomers(g) if r[4] not in docs]
print("second check: papers absent from the open half")
for n, f in (("C1", drift), ("C2", pwa_gap)): o = f(R); print(n, "n", len(R), "value %.3f p %.2g" % (o, low(boot(R, f, rng), o, 0)))
h = {k: [r for r in v if r["doc"] not in docs] for k, v in g.items()}; v = np.array(list(bfac_lhcb({k: x for k, x in h.items() if x}).values()))
T = np.array([(rng.choice([-1, 1], len(v)) * v).mean() for _ in range(20000)]); print("C5 n", len(v), "value %.3f p %.2g" % (v.mean(), (np.sum(T >= v.mean()) + 1) / 20001))
