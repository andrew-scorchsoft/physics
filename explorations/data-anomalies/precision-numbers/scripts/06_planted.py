"""Plant known signals in scrambled OPEN data; count how often p<0.05 (power)
and how often scrambled data alone gives p<0.05 (should be about 5%)."""
from claims import *
rng = np.random.default_rng(SEED + 6); g = load("open"); R = newcomers(g); NT = 60; NB = 300
def rate(make, stat, null): 
    c = 0
    for _ in range(NT):
        d = make(); o = stat(d); T = boot(d, stat, rng, NB); c += (np.sum(T <= null) + 1) / (len(T) + 1) < .05
    return c / NT
def scr(slope):
    z = [r[2] for r in R]; z = np.array(z)[rng.permutation(len(z))]
    return [(r[0], r[1], q * (1 + slope * (r[1] - 1990) / 30), *r[3:]) for r, q in zip(R, z)]
print("C1 scrambled", rate(lambda: scr(0), drift, 0), "| planted: scatter up 30% in 30 yr", rate(lambda: scr(.3), drift, 0), "| up 60%", rate(lambda: scr(.6), drift, 0))
def scrp(f):
    z = np.array([r[2] for r in R])[rng.permutation(len(R))]; return [(*r[:2], q * (f if r[3] in PWA else 1), *r[3:]) for r, q in zip(R, z)]
print("C2 scrambled", rate(lambda: scrp(1), pwa_gap, 0), "| planted x1.5", rate(lambda: scrp(1.5), pwa_gap, 0))
def nuc(ks, s, up):
    t = np.unique([f"{z//6},{m//6}" for z, m in ks], return_inverse=True)[1]; c = 0
    for _ in range(NT * 2):
        q = s * (.7 * rng.standard_normal(len(ks)) + .714 * rng.standard_normal(t.max() + 1)[t]); o = rsig(q); T = tileboot(ks, q, rsig, rng, NB)
        c += ((np.sum(T <= 1) if up else np.sum(T >= 1)) + 1) / (NB + 1) < .05
    return c / NT / 2
ks, _ = extrap("open"); print("C3 honest errors", nuc(ks, 1, False), "| planted 0.7", nuc(ks, .7, False))
ks, _ = revise("open", 2012, 2020); print("C4 honest errors", nuc(ks, 1, True), "| planted 1.4", nuc(ks, 1.4, True))
v = np.array(list(bfac_lhcb(g).values()))
def c5(add):
    c = 0
    for _ in range(300):
        w = rng.choice([-1, 1], len(v)) * (v - v.mean()) + add; T = (rng.choice([-1, 1], (1000, len(v))) * w).mean(1); c += (np.sum(T >= w.mean()) + 1) / 1001 < .05
    return c / 300
print("C5 scrambled", c5(0), "| planted 0.2 sigma", c5(.2), "| planted 0.4 sigma", c5(.4))
# two of the null tests: how big a signal would they have seen?
P = Pulls(g); shuf = within_shuffle(P, rng); ry = rank_in(P, P.year); mag = np.where(P.m > 0, 1, -1)
for a in (0, .03, .06, .1):
    c = 0
    for _ in range(60):
        z = cz(P)[shuf()] * mag + a * ry; o = np.mean(z * ry); T = [np.mean(z[shuf()] * ry) for _ in range(100)]; c += (np.sum(np.abs(T) >= abs(o)) + 1) / 101 < .05
    print(f"P04 drift with year, planted {a} sigma per rank unit: found", c / 60)
r20 = residuals(ame("mass20.txt")); kk = [k for k in r20 if tile_half(*k) == "open"]; As = np.array([sum(k) for k in kk]); r = np.array([r20[k] for k in kk]) * np.sqrt(As); r = r / rsig(r)
magic = lambda x: min(abs(x - m) for m in (8, 20, 28, 50, 82, 126)); far = np.array([magic(z) > 2 and magic(n) > 2 and abs(z - n) > 1 for z, n in kk]); o_ = np.lexsort((np.array(kk)[:, 1], np.array(kk)[:, 0])); inv = np.argsort(o_)
def sm(v): return sum(np.var([v[far & (As % 2 == p) & (As % 4 == c)].mean() for c in range(4) if np.any(far & (As % 2 == p) & (As % 4 == c))]) for p in range(2))
roll = lambda v: np.clip(v, -4, 4)[o_][np.roll(np.arange(len(v)), rng.integers(20, len(v) - 20))][inv]
sc = np.median(np.abs([r20[k] for k in kk])) / .6745
for a in (0, .2, .4, .7):
    c = 0
    for _ in range(60):
        z = roll(r) + a * np.where(As % 4 < 2, 1, -1); T = [sm(roll(z)) for _ in range(100)]; c += (np.sum(np.array(T) >= sm(z)) + 1) / 101 < .05
    print(f"N11 four-nucleon rhythm, planted +-{a*sc:.0f} keV: found", c / 60)
