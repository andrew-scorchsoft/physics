from nuclear import *
from scipy import stats
import sys, csv, collections
rng = np.random.default_rng(SEED + 3); out = []; H = lambda k: tile_half(*k) == "open"
def log(i, name, n, stat, val, null, p, note=""):
    out.append([i, "nuclear", name, n, stat, val, null, p, note]); print(i, name, "| n", n, "|", stat, val, "| null", null, "| p", p, note, flush=True)
def tid(ks): return np.unique([f"{z//6},{n//6}" for z, n in ks], return_inverse=True)[1]
def flip(v, t, n=4000):
    s = np.bincount(t, v); T = np.array([(rng.choice([-1, 1], len(s)) * s).sum() for _ in range(n)]); return (np.sum(np.abs(T) >= abs(s.sum())) + 1) / (n + 1)
A = {y: ame(f) for y, f in ((1995, "mass_exp.mas95"), (2003, "mass03.txt"), (2012, "mass12.txt"), (2016, "mass16.txt"), (2020, "mass20.txt"))}
rev = {}
for i, a, b in (("N01", 1995, 2003), ("N02", 2003, 2012), ("N03", 2012, 2020)):
    ks = [k for k in A[a] if H(k) and k in A[b] and not A[a][k][2] and not A[b][k][2] and A[b][k][1] < .9 * A[a][k][1] and k[0] > 1]
    q = np.array([(A[b][k][0] - A[a][k][0]) / (A[a][k][1]**2 - A[b][k][1]**2)**.5 for k in ks]); t = tid(ks); rev[a] = (ks, q)
    w = np.median(np.abs(q)) / .6745; nt = t.max() + 1; B = []
    for _ in range(2000):
        # null: honest errors, fully shared inside half of each block (correlated network)
        z = rng.standard_normal(len(q)) * .7 + rng.standard_normal(nt)[t] * .714; B.append(np.median(np.abs(z)) / .6745)
    log(i, f"revisions of masses {a} to {b}", len(q), "robust sigma; fraction beyond 3", f"{w:.3g}; {np.mean(np.abs(q) > 3):.3g}", f"1+-{np.std(B):.2g}; 0.003", f"{(np.sum(np.array(B) >= w) + 1) / 2001:.2g}")
ks = sum([rev[a][0] for a in rev], []); q = np.concatenate([np.clip(rev[a][1], -4, 4) for a in rev]); t = tid(ks)
log("N04", "measured masses always get revised the same way", len(q), "mean revision (sigma, + is heavier)", f"{q.mean():.3g}", "0", f"{flip(q, t):.2g}")
rich = np.array([z < (z + n) / (1.98 + .0155 * (z + n)**(2 / 3)) for z, n in ks])
for i, j, nm in (("N23", rich, "neutron-rich"), ("N24", ~rich, "proton-rich")):
    log(i, f"revisions of measured masses go one way, {nm} side", int(j.sum()), "mean revision (sigma, + is heavier)", f"{q[j].mean():.3g}", "0", f"{flip(np.where(j, q, 0), t):.2g}")
for i, a, b in (("N25", 1995, 2020), ("N26", 2012, 2020)):
    kk = [k for k in A[a] if H(k) and k in A[b] and not A[a][k][2] and not A[b][k][2] and A[b][k][1] < .5 * A[a][k][1] and k[0] > 1]
    qq = np.array([(A[b][k][0] - A[a][k][0]) / np.hypot(A[a][k][1], A[b][k][1]) for k in kk]); tt = tid(kk); w = np.median(np.abs(qq)) / .6745
    Bm = [np.median(np.abs(rng.standard_normal(len(qq)) * .7 + rng.standard_normal(tt.max() + 1)[tt] * .714)) / .6745 for _ in range(2000)]
    log(i, f"masses {a} to {b} whose error at least halved, most generous error allowance", len(qq), "robust sigma; fraction beyond 3", f"{w:.3g}; {np.mean(np.abs(qq) > 3):.3g}", f"at most 1+-{np.std(Bm):.2g}; 0.003", f"{(np.sum(np.array(Bm) >= w) + 1) / 2001:.2g}")
ks, q = [], []
for a, b in ((1995, 2003), (2003, 2012), (2012, 2020)):
    for k in A[a]:
        if H(k) and A[a][k][2] and k in A[b] and not A[b][k][2] and k[0] > 7: ks.append(k); q.append((A[b][k][0] - A[a][k][0]) / np.hypot(A[a][k][1], A[b][k][1]))
ks = ks; q = np.array(q); t = tid(ks); w = np.median(np.abs(q)) / .6745
log("N05", "extrapolated masses, once measured, miss by more than their stated error", len(q), "robust sigma; fraction beyond 3", f"{w:.3g}; {np.mean(np.abs(q) > 3):.3g}", "1; 0.003", f"{stats.binomtest(int(np.sum(np.abs(q) < .6745)), len(q)).pvalue:.2g}")
qc = np.clip(q, -4, 4); log("N06", "extrapolated masses miss in one direction", len(q), "mean miss (sigma, + is heavier than guessed)", f"{qc.mean():.3g}", "0", f"{flip(qc, t):.2g}")
beta = lambda Z, A_: Z - A_ / (1.98 + .0155 * A_**(2 / 3))
rich = np.array([-np.sign(beta(z, z + n)) for z, n in ks]); 
for i, s, nm in (("N07", 1, "neutron-rich"), ("N08", -1, "proton-rich")):
    j = rich == s; log(i, f"same, {nm} side", int(j.sum()), "mean miss (sigma)", f"{qc[j].mean():.3g}", "0", f"{flip(np.where(j, qc, 0), t):.2g}")
par = np.array([(z % 2) * 2 + n % 2 for z, n in ks]); g = [qc[par == i] for i in range(4)]
log("N09", "miss depends on odd or even numbers", len(q), "mean miss even-even/even-odd/odd-even/odd-odd", " ".join(f"{x.mean():.2f}" for x in g), "equal", f"{stats.kruskal(*g).pvalue:.2g}")
# residuals from local smoothness
r20 = residuals(A[2020]); ks = [k for k in r20 if H(k)]; r = np.array([r20[k] for k in ks]); Z = np.array([k[0] for k in ks]); N = np.array([k[1] for k in ks]); As = Z + N; t = tid(ks)
sc = 1 / np.sqrt(As); r = r / (np.median(np.abs(r)) / .6745); base = r.copy()
print("residual scale keV", np.median(np.abs([r20[k] for k in ks])) / .6745, len(ks))
rc = np.clip(r, -4, 4); magic = lambda x: min(abs(x - m) for m in (8, 20, 28, 50, 82, 126))
far = np.array([magic(z) > 2 and magic(n) > 2 and abs(z - n) > 1 for z, n in ks])
def shift(st, n=1000):
    """null: slide the residual pattern along the chart by random lags, keeping its texture"""
    o = np.lexsort((N, Z)); inv = np.argsort(o); T = [st(rc[o][np.roll(np.arange(len(o)), rng.integers(20, len(o) - 20))][inv]) for _ in range(n)]; ob = st(rc)
    T = np.array(T); return ob, T.mean(), T.std(), (np.sum(np.abs(T - T.mean()) >= abs(ob - T.mean())) + 1) / (n + 1)
def spread_mod(m, v):
    s = 0
    for p in range(2):
        g = [x[far & (As % 2 == p) & (As % m == c)] for c in range(m) for x in [v]]; g = [x.mean() for x in g if len(x) > 5]; s += np.var(g)
    return s
for i, m in (("N10", 3), ("N11", 4), ("N12", 5)):
    ob, mu, sd, p = shift(lambda v: spread_mod(m, v)); log(i, f"mass residual repeats every {m} nucleons", int(far.sum()), "variance of class means", f"{ob:.3g}", f"{mu:.3g}+-{sd:.2g}", f"{p:.2g}", "away from magic numbers and N=Z")
gs, iso = nubase()
def cor(i, nm, val, absr=False, note=""):
    j = np.array([x is not None and np.isfinite(x) for x in val]) & far; x = stats.rankdata(np.array([y if y is not None else 0 for y in val], float)[j]); x = (x - x.mean()) / x.std()
    # remove smooth A dependence of the comparison variable
    a = As[j] / 100.; X = np.c_[np.ones(len(a)), a, a**2, a**3]; x = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ob, mu, sd, p = shift(lambda v: np.mean((np.abs(v) if absr else v)[j] * x)); log(i, nm, int(j.sum()), "mean product", f"{ob:.3g}", f"{mu:.3g}+-{sd:.2g}", f"{p:.2g}", note)
cor("N13", "mass residual linked to how well the mass is measured", [A[2020][k][1] for k in ks])
cor("N14", "size of mass residual linked to measurement error", [A[2020][k][1] for k in ks], True)
cor("N15", "mass residual linked to half-life", [gs[k]["T"] if k in gs else None for k in ks])
cor("N16", "mass residual linked to year of discovery", [gs[k]["year"] if k in gs else None for k in ks])
cor("N17", "mass residual linked to nuclear spin", [gs[k]["J"] if k in gs else None for k in ks])
hasiso = {(x["Z"], x["N"]) for x in iso}; cor("N18", "nuclei with isomers sit off the smooth surface", [float(k in hasiso) for k in ks])
pr = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109}
cor("N19", "element number is prime (should do nothing)", [float(z in pr) if z % 2 else None for z in Z], note="negative control, odd Z only")
# half-lives
T = [v for k, v in gs.items() if H(k) and v["T"]]
d1 = np.array([int(re.search(r"[1-9]", x["t"])[0]) for x in T if re.search(r"[1-9]", x["t"])]); b = np.log10(1 + 1 / np.arange(1, 10)); c = np.bincount(d1, minlength=10)[1:]
log("N20", "first digits of half-lives follow Benford's law", len(d1), "counts 1-9", " ".join(map(str, c)), " ".join(f"{x:.0f}" for x in b * len(d1)), f"{stats.chisquare(c, b * len(d1)).pvalue:.2g}")
lt = np.sort(np.log10([x["T"] for x in T])); lt = lt[(lt > -3) & (lt < 6)]; kd = stats.gaussian_kde(lt, .35)
g = np.linspace(-3, 6, 400); cdf = np.cumsum(kd(g)); cdf /= cdf[-1]; D0 = stats.kstest(lt, lambda x: np.interp(x, g, cdf)).statistic
sm = lambda: np.sort(np.interp(rng.random(len(lt)), cdf, g)); 
def ph(v): return abs(np.mean(np.exp(2j * np.pi * v)))
Tm = [ph(sm()) for _ in range(2000)]; log("N21", "half-lives bunch at particular points in each factor of ten", len(lt), "rhythm amplitude", f"{ph(lt):.3g}", f"{np.mean(Tm):.3g}+-{np.std(Tm):.2g}", f"{(np.sum(np.array(Tm) >= ph(lt)) + 1) / 2001:.2g}")
E = np.sort([x["E"] for x in iso if tile_half(x["Z"], x["N"]) == "open"]); gp = np.diff(E[(E > 20) & (E < 1500)]); 
f = lambda e: np.sum(np.diff(np.sort(e)) < .1); e0 = E[(E > 20) & (E < 1500)]; k = [f(e0 + rng.normal(0, 15, len(e0))) for _ in range(2000)]
log("N22", "isomer energies cluster at shared values", len(e0), "pairs within 0.1 keV", f(e0), f"{np.mean(k):.3g}+-{np.std(k):.2g}", f"{(np.sum(np.array(k) >= f(e0)) + 1) / 2001:.2g}")
if len(sys.argv) > 1:
    with open(sys.argv[1], "w", newline="") as fh: csv.writer(fh, lineterminator="\n").writerows(out)
