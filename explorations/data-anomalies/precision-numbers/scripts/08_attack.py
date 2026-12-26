"""After the hidden run: look for ordinary explanations, on all the data.
Nothing here is a fresh test of the claims."""
from claims import *
rows = pdg_rows(); g = {**load("open", rows), **load("hidden", rows)}; rng = np.random.default_rng(SEED + 11)
allR = newcomers(g); R = [r for r in allR if r[3] not in SKIP]
def tab(R, lab):
    s = []
    for a, b in ((1970, 1980), (1980, 1990), (1990, 2000), (2000, 2010), (2010, 2020), (2020, 2027)):
        z = np.array([r[2] for r in R if a <= r[1] < b]); s.append(f"{rsig(z):.2f}/{100*np.mean(abs(z)>3):.0f}%/{len(z)}" if len(z) > 14 else f"-/{len(z)}")
    print(f"{lab:46s}", "  ".join(s))
print("robust sigma / beyond 3 sigma / number, by decade 1970s ... 2020s")
tab(R, "used by PDG, no partial-wave"); tab([r for r in allR if r[3] in PWA], "partial-wave")
# 1. survivorship: put back results PDG lists but leaves out for reasons other than being replaced
gone = re.compile(r"repl|see |supers|includ|updat|reanal|same|Kinematic|superced", re.I)
gg = collections.defaultdict(list)
seen = set()
for r in sorted(rows, key=lambda r: not (r["used"] and r["place"] == "U")):
    if r["lim"] or not r["ep"] or not r["en"] or r["id"] not in g: continue
    used = r["used"] and r["place"] == "U"
    if not used and (gone.search(r["comment"] or "") or (r["id"], r["doc"]) in seen): continue
    seen.add((r["id"], r["doc"])); gg[r["id"]].append(dict(r, u=used))
for v in gg.values(): v.sort(key=lambda r: (r["year"] or 0, r["mid"]))
n = {d: [0, 0] for d in range(1970, 2030, 10)}
for v in gg.values():
    for r in v:
        d = r["year"] // 10 * 10
        if d in n and r["tech"] not in SKIP: n[d][0] += 1; n[d][1] += not r["u"]
print("share left out by PDG for other reasons:", {d: f"{b}/{a}={b/a:.2f}" for d, (a, b) in n.items()})
RR = [r for r in newcomers(gg) if r[3] not in SKIP]; tab(RR, "including results PDG left out"); o = drift(RR); print("  C1 statistic with them", round(o, 3), "p %.2g" % low(boot(RR, drift, rng, 1000), o, 0))
# 2. what else changes with the years?
info = {}
for k, v in g.items():
    for r in v: info[(k, r["doc"])] = r
yr = np.array([r[1] for r in R]); z = np.abs([r[2] for r in R]); j = yr >= 1990
sy = np.array([(lambda q: (q["syst"] / q["ep"]) if q["syst"] else np.nan)(info[(r[5], r[4])]) for r in R])
typ = np.array([(info[(r[5], r[4])]["type"] or "?")[:1] for r in R])
for nm, s in (("statistics-dominated", sy < .6), ("systematics-dominated", sy > .75)): tab([r for r, q in zip(R, s) if q], nm); print("  rank correlation from 1990", round(stats.spearmanr(yr[j & s], z[j & s]).statistic, 3), int((j & s).sum()))
for t, nm in (("B", "branching fractions"), ("M", "masses"), ("G", "widths"), ("T", "lifetimes")): tab([r for r, q in zip(R, typ) if q == t], nm); s = typ == t; print("  rank correlation from 1990", round(stats.spearmanr(yr[j & s], z[j & s]).statistic, 3))
# split at 2000: is it a rise, or just an unusually calm 1990s?
for a in (1995, 2000, 2005, 2010): s = yr >= a; print("  start", a, "rank correlation", round(stats.spearmanr(yr[s], z[s]).statistic, 3), "n", s.sum())
# leave out each particle
base = drift(R); by = collections.Counter(r[0] for r in R if r[1] >= 1990); print("leave one particle out:", sorted((round(drift([r for r in R if r[0] != p]), 3), p) for p, _ in by.most_common(15))[:3])
# one entry per paper (its median pull)
D = collections.defaultdict(list)
for r in R: D[r[4]].append(r)
one = [(v[0][0], v[0][1], np.median(np.abs([r[2] for r in v])), v[0][3], v[0][4], v[0][5]) for v in D.values()]; o = drift(one); print("one number per paper", round(o, 3), "n", sum(r[1] >= 1990 for r in one), "p %.2g" % stats.spearmanr([r[1] for r in one if r[1] >= 1990], [r[2] for r in one if r[1] >= 1990]).pvalue)
# C2: repeated analyses of the same scattering data
print("PWA: share of results with no systematic error quoted", round(np.mean([not r["syst"] for v in g.values() for r in v if r["tech"] in PWA]), 2), "others", round(np.mean([not r["syst"] for v in g.values() for r in v if r["tech"] not in SKIP]), 2))
print("PWA papers behind C2 results:", len({r[4] for r in allR if r[3] in PWA and r[1] >= 2010}), "for", sum(r[3] in PWA and r[1] >= 2010 for r in allR))
# C3: by table and by distance from the measured region
A = {y: ame(f) for y, f in MASS.items()}
for a, b in ((1995, 2003), (2003, 2012), (2012, 2016), (2016, 2020)):
    q, dist, er = [], [], []
    for k in A[a]:
        if A[a][k][2] and k in A[b] and not A[b][k][2] and k[0] > 7:
            q.append((A[b][k][0] - A[a][k][0]) / np.hypot(A[a][k][1], A[b][k][1])); er.append(A[a][k][1])
            dist.append(min(abs(k[0] - m[0]) + abs(k[1] - m[1]) for m in A[a] if not A[a][m][2] and abs(k[0] - m[0]) < 8 and abs(k[1] - m[1]) < 8) if any(not A[a][m][2] and abs(k[0]-m[0]) < 8 and abs(k[1]-m[1]) < 8 for m in A[a]) else 9)
    q = np.array(q); dist = np.array(dist); print("C3", a, b, "n", len(q), "sigma", round(rsig(q), 2), "1 step", round(rsig(q[dist == 1]), 2), (dist == 1).sum(), "further", round(rsig(q[dist > 1]), 2), (dist > 1).sum(), "beyond 2", round(np.mean(abs(q) > 2), 3), "median stated error keV", np.median(er))
for h in ("open", "hidden"):
    ks, q = revise(h, 2012, 2020); print("C4", h, len(q), round(rsig(q), 2), "beyond 3", round(np.mean(abs(q) > 3), 3))
