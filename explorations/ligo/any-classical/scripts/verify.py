"""Quick checks (a few seconds, needs numpy and scipy). The slower second method is sdp.py, which needs cvxpy."""
import numpy as np
from floors import positions, pull, lower, upper, matching, checker, without_long_waves
from slow import chain, system, never_entangles, report
import limits


def ok(name, good):
    print(("pass  " if good else "FAIL  ") + name)
    assert good, name


def w_of(k, side):
    s = np.repeat(np.asarray(side, bool), 3)
    return np.where(s[:, None] & ~s[None], k, 0) - np.where(~s[:, None] & s[None], k, 0)


def absroot(m):
    e, v = np.linalg.eigh(m)
    return v @ np.diag(np.sqrt(np.clip(e, 0, None))) @ v.T


# Theorem 1: the bound for one cut is reached, and can't be beaten
p = positions("sc", 3); k = pull(p); s = checker(p); w = w_of(k, s); n = 27
d = absroot(w @ w.T)
ok("one cut: explicit noise reaches the bound", abs(np.trace(d) / 2 - lower(k, s)) < 1e-6)
ok("one cut: that noise never entangles", np.linalg.eigvalsh(d + 1j * w).min() > -1e-9)
ok("planted failure: 1% less noise entangles", np.linalg.eigvalsh(.99 * d + 1j * w).min() < -1e-3)
rng = np.random.default_rng(0); worst = 9
for _ in range(200):                      # random linked noise, scaled down until it just stops entangling
    a = rng.normal(size=(81, 81)); r = a @ a.T + .05 * np.eye(81) * rng.random()
    L = np.linalg.inv(np.linalg.cholesky(r)); t = np.abs(np.linalg.eigvalsh(1j * L @ w @ L.T)).max()
    worst = min(worst, t * np.trace(r) / 2 / lower(k, s))
ok(f"200 random linked noises all heat more (least ratio {worst:.2f})", worst >= 1 - 1e-9)

# The local-measurement model passes every cut tried
q = absroot(np.kron(np.eye(n), np.ones((3, 3))) * (k @ k)) / 2
d = q + k @ np.linalg.inv(q) @ k / 4
ok("local model: heat matches the formula", abs(np.trace(d) / 2 - upper(k)) < 1e-6)
ok("local model: 200 random cuts, none entangles",
   min(np.linalg.eigvalsh(d + 1j * w_of(k, rng.random(n) < .5)).min() for _ in range(200)) > -1e-9)

# Size and long-range pull
v = [lower(pull(positions("sc", m)), checker(positions("sc", m))) / m ** 3 for m in (4, 6, 8)]
ok("heat per kg levels off with size", v[0] < v[1] < v[2] < 5 and v[2] - v[1] < v[1] - v[0])
ok("pairing gives 2 per kg", abs(matching(positions("sc", 4)) / 64 - 2) < 1e-12)
p6 = positions("sc", 6); k6 = pull(p6)
f = [without_long_waves(k6, checker(p6), p6, x) / 216 for x in (0, .1)]
ok("smooth noise screens little (10% of patterns free)", f[1] > .8 * f[0])

# Two bodies: shaking both alike lets their relative noise vanish
K = 1.0
for big in (1e2, 1e4):
    e = K ** 2 / (2 * big); D = np.array([[big + e, big], [big, big + e]])
    ok(f"pair, common noise {big:.0e}: relative noise {2*e:.0e}, still no entangling",
       np.linalg.eigvalsh(D + 1j * K * np.array([[0, 1], [-1, 0]])).min() > -1e-9)

# Slow messages
r = report(Om=1e-2)
ok("memoryless chain: simulation agrees with formula", abs(r["white"] / r["floor"] - 1) < 5e-3)
ok("slow chain: simulation agrees with spectrum", abs(r["slow"] / r["spectrum"] - 1) < 2e-2)
ok("slow chain: Newton's pull is exact at rest", r["static_error"] < 1e-9)
ok("slow chain: never entangles", r["ppt"] > -1e-9)
ok(f"slow chain heats {r['slow']/r['floor']:.0e} of the memoryless floor", r["slow"] < 1e-3 * r["floor"])
S, kk = chain(6, js=0); A, N = system(S, kk, .01, .01); N[24:, 24:] *= .5
ok("planted failure: a record with half its noise is caught", min(never_entangles(A, N, 6, np.arange(6) % 2 == 0)) < -1e-9)

# Numbers
ok("copper limit, c = 1, is the published 9 pm", abs(limits.shortest(1e-11) / 0.9e-11 - 1) < .03)
ok("neutron star gives about 1.3e-10 W/kg", abs(limits.LIMITS[4][1] / 1.35e-10 - 1) < .05)
print("all passed")
