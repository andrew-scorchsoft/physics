from pdg_tests import *
import csv, sys, re
rng = np.random.default_rng(SEED + 1)
half = "open"
rows = pdg_rows(); g = load(half, rows); P = Pulls(g); z = P.z
out = []
def log(i, name, n, stat, val, null, p, note=""):
    out.append([i, "PDG", name, n, stat, val, null, p, note]); print(i, name, "| n", n, "|", stat, val, "| null", null, "| p", p, note, flush=True)
f = lambda a: f"{a:.4g}"
# null draws: same errors, honest Gaussians
sims = []
for _ in range(200):
    sims.append(Pulls({k: sim(v, rng, m) for (k, v), m in zip(g.items(), [P.m[ix[0]] for ix in P.idx])}).z)
def simtest(i, name, st, statname, note=""):
    t = np.array([st(s) for s in sims]); o = st(z); p = (np.sum(np.abs(t - t.mean()) >= abs(o - t.mean())) + 1) / 201
    log(i, name, len(z), statname, f(o), f"{t.mean():.4g}+-{t.std():.2g}", f(p), note)
simtest("P01", "typical spread of measurements about each other", lambda s: np.median(np.abs(s)) / .6745, "robust sigma of leave-one-out pulls")
simtest("P02", "far outliers", lambda s: np.mean(np.abs(s) > 3), "fraction beyond 3 sigma")
def gp(z):
    c = [];
    for ix in P.idx: c.append(np.sum(z[ix]**2) / len(ix))
    return np.array(c)
simtest("P03", "quantities that agree too well", lambda s: np.mean(gp(s) < .1), "fraction with mean pull^2 < 0.1")
n = len(z); shuf = within_shuffle(P, rng)
c = cz(P); mag = np.where(P.m > 0, 1, -1)
def perm(i, name, sel, var, w, statname, note=""):
    st = lambda o: np.mean((var[o] * w)[sel]); obs = np.mean((var * w)[sel])
    p, mu, sd = perm_p(st, obs, shuf); log(i, name, int(sel.sum()), statname, f(obs), f"{mu:.3g}+-{sd:.2g}", f(p), note)
ry = rank_in(P, P.year); rs = rank_in(P, P.rel)
ty = np.array([r["type"] or "" for r in P.rows]); br = np.char.startswith(ty.astype(str), "B")
al = np.ones(n, bool)
perm("P04", "values shrink (or grow) with publication year", al, c * mag, ry, "mean of size-pull x year rank")
perm("P05", "same, branching fractions only", br, c * mag, ry, "mean of size-pull x year rank")
perm("P06", "less precise measurements give bigger values", al, c * mag, rs, "mean of size-pull x error rank")
perm("P07", "same, branching fractions only", br, c * mag, rs, "mean of size-pull x error rank")
first = np.zeros(n)
for ix in P.idx: first[ix] = -1 / max(1, len(ix) - 1); first[ix[0]] = 1
perm("P08", "first published value is high", al, c * mag, first, "first minus rest")
# bandwagon: neighbours in time alike
def lag(o):
    v = c[o]; same = P.gi[1:] == P.gi[:-1]; return np.mean((v[1:] * v[:-1])[same])
p, mu, sd = perm_p(lag, lag(np.arange(n)), shuf); log("P09", "neighbours in time agree with each other (bandwagon)", n, "lag-1 product", f(lag(np.arange(n))), f"{mu:.3g}+-{sd:.2g}", f(p))
absz = np.minimum(np.abs(z), 5)
perm("P10", "older measurements are worse behaved", al, absz, ry, "|pull| x year rank")
# experiment lean: does one experiment sit on the same side everywhere?
tech = np.array([r["tech"] or "" for r in P.rows]); 
def lean(v):
    s = 0
    for t, ix in tix: s += v[ix].sum()**2 / len(ix)
    return s / len(tix)
tc = collections.Counter(tech); tix = [(t, np.where(tech == t)[0]) for t, k in tc.items() if k >= 30 and t]
v = c * mag; o0 = np.arange(n); p, mu, sd = perm_p(lambda o: lean(v[o]), lean(v), shuf, two=False)
log("P11", "some experiments lean high or low everywhere", n, f"mean lean^2 of {len(tix)} experiments", f(lean(v)), f"{mu:.3g}+-{sd:.2g}", f(p), "; ".join(f"{t} {v[i].sum()/len(i)**.5:+.1f}" for t, i in sorted(tix, key=lambda a: -abs(v[a[1]].sum() / len(a[1])**.5))[:4]))
def leanabs(v): 
    return sum((v[ix].mean() - v.mean())**2 * len(ix) for t, ix in tix) / len(tix)
p, mu, sd = perm_p(lambda o: leanabs(absz[o]), leanabs(absz), shuf, two=False)
log("P12", "some experiments scatter more than others", n, "between-experiment variance of |pull|", f(leanabs(absz)), f"{mu:.3g}+-{sd:.2g}", f(p))
st = np.array([r["stat"] or np.nan for r in P.rows]); sy = np.array([r["syst"] or np.nan for r in P.rows]); fr = np.nan_to_num(sy / np.hypot(st, sy), nan=.5)
perm("P13", "systematics-dominated measurements scatter more", np.isfinite(sy), absz, rank_in(P, fr), "|pull| x systematic share rank")
yy = P.year; ph = np.exp(2j * np.pi * yy / 11.0)
def cyc(o): return abs(np.mean(c[o] * mag * ph))
p, mu, sd = perm_p(cyc, cyc(o0), shuf, two=False); log("P14", "11-year (solar cycle) rhythm in values", n, "amplitude", f(cyc(o0)), f"{mu:.3g}+-{sd:.2g}", f(p))
al1 = np.array([ord((r["doc"] or "A")[0]) for r in P.rows], float)
perm("P15", "first letter of the lead author (should do nothing)", al, c * mag, rank_in(P, al1), "size-pull x alphabet rank", "negative control")
par = np.array([len(re.sub(r"\D", "", (r["text"] or "").split("+")[0])) for r in P.rows], float)
sk = np.array([np.log(r["ep"] / abs(r["en"])) for r in P.rows]); 
perm("P16", "lopsided error bars point the right way", np.abs(sk) > .02, c, np.sign(sk), "pull x sign of (upper-lower error)")
# last digits
def last(t):
    m = re.match(r"\s*-?\s*(\d+\.?\d*)", t or ""); return int(m[1][-1]) if m else None
rr = [r for r in rows if pdgs[particle(r["id"])] == half and r["ep"] and not r["lim"]] if (pdgs := pdg_split(rows)) else []
ld = [last(r["text"]) for r in rr if len(re.sub(r"[^\d]", "", re.match(r"\s*-?\s*(\d*\.?\d*)", r["text"] or "")[1])) >= 3]
ld = np.array([d for d in ld if d is not None]); cnt = np.bincount(ld, minlength=10)
log("P17", "last digit of measured values uniform", len(ld), "counts 0-9", " ".join(map(str, cnt)), "flat", f(stats.chisquare(cnt).pvalue))
log("P18", "odd versus even last digits", len(ld), "odd fraction", f(cnt[1::2].sum() / cnt.sum()), "0.5", f(stats.binomtest(int(cnt[1::2].sum()), int(cnt.sum())).pvalue))
nz = cnt[[1,2,3,4,6,7,8,9]]; log("P19", "last digits other than 0 and 5 uniform", int(nz.sum()), "counts", " ".join(map(str, nz)), "flat", f(stats.chisquare(nz).pvalue))
# significance pile-ups
sig = np.array([abs(r["x"]) / (r["en"] and abs(r["en"]) if r["x"] > 0 else r["ep"]) for r in rr])
for i, t in (("P20", 3.), ("P21", 5.)):
    lo, hi = np.sum((sig > t - .4) & (sig < t)), np.sum((sig >= t) & (sig < t + .4)); lo2, hi2 = lo, hi
    # smooth expectation from the wider neighbourhood
    b = np.arange(t - 1.6, t + 1.61, .4); h = np.histogram(sig, b)[0]; q = np.polyfit((b[1:] + b[:-1])[[0,1,2,5,6,7]] / 2, h[[0,1,2,5,6,7]], 2); e = np.polyval(q, [t - .2, t + .2])
    pr = stats.binomtest(int(hi), int(hi + lo), e[1] / e.sum()).pvalue
    log(i, f"jump in number of results just above {t:.0f} sigma", int(lo + hi), f"below/above {lo}/{hi}", f(hi / (hi + lo)), f(e[1] / e.sum()), f(pr))
# CP asymmetries
cp = [r for r in rr if re.search(r"^A_\{?CP|A_\{CP\}", r["desc"]) and r["place"] == "U"]
zz = np.array([r["x"] / (r["ep"] + abs(r["en"])) * 2 for r in cp])
log("P22", "matter-antimatter asymmetries lean one way", len(zz), "fraction positive", f(np.mean(zz > 0)), "0.5", f(stats.binomtest(int(np.sum(zz > 0)), len(zz)).pvalue) if len(zz) else "")
core = zz[np.abs(zz) < 3]; q = np.median(np.abs(core)) / .6745
t = [np.median(np.abs((a := rng.standard_normal(len(zz)))[np.abs(a) < 3])) / .6745 for _ in range(2000)]
log("P23", "spread of small matter-antimatter asymmetries", len(core), "robust sigma about zero", f(q), f"{np.mean(t):.3g}+-{np.std(t):.2g}", f((np.sum(np.abs(np.array(t) - np.mean(t)) >= abs(q - np.mean(t))) + 1) / 2001))
# particle minus antiparticle: same doc or same quantity, '+' vs '-'
d = []
G = collections.defaultdict(list)
for r in rr:
    if r["charge"] in ("+", "-"): G[(r["id"], r["doc"], r["comment"])].append(r)
for k, v2 in G.items():
    a = [r for r in v2 if r["charge"] == "+"]; b = [r for r in v2 if r["charge"] == "-"]
    if len(a) == 1 and len(b) == 1: d.append((a[0]["x"] - b[0]["x"]) / np.hypot(a[0]["ep"], b[0]["ep"]))
d = np.array(d); 
if len(d): log("P24", "particle versus antiparticle, same paper", len(d), "median difference/sigma; rms", f"{np.median(d):.3g}; {np.sqrt(np.mean(np.clip(d,-5,5)**2)):.3g}", "0; 1", f(stats.wilcoxon(d).pvalue))
# type dependence
def tw(o): 
    return np.array([np.median(np.abs(z[ix])) for ix in tyx])
lab = np.array([("mass" if t == "M" else "width" if t == "G" else "life" if t == "T" else "branching" if t.startswith("B") else "other") for t in ty]); names = ["mass", "width", "life", "branching", "other"]
gl = np.array([lab[ix[0]] for ix in P.idx]); med = np.array([np.mean(np.minimum(np.abs(z[ix]), 5)) for ix in P.idx])
H = stats.kruskal(*[med[gl == a] for a in names if np.sum(gl == a) > 5]); log("P25", "kind of quantity affects scatter", len(med), "mean |pull| " + "/".join(names), " ".join(f(med[gl == a].mean()) for a in names), "equal (Kruskal-Wallis)", f(H.pvalue))
if len(sys.argv) > 1:
    with open(sys.argv[1], "w", newline="") as fh: csv.writer(fh, lineterminator="\n").writerows(out)
