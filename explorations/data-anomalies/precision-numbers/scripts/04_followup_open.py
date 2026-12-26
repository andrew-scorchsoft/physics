from followup import *
import csv, sys
rng = np.random.default_rng(SEED + 4); out = []
def log(i, name, n, stat, val, null, p, note=""):
    out.append([i, "PDG follow-up", name, n, stat, val, null, p, note]); print(i, name, "| n", n, "|", stat, val, "| null", null, "| p", p, note, flush=True)
rows = pdg_rows(); g = load("open", rows)
B = lambda t: t.startswith("B")
for i, nm, ty, ms in (("F01", "branching fractions, all", B, 0), ("F02", "branching fractions, typically over 5 sigma", B, 5), ("F03", "masses", lambda t: t == "M", 0), ("F04", "widths", lambda t: t == "G", 0), ("F05", "lifetimes", lambda t: t == "T", 0), ("F06", "everything else", lambda t: not B(t) and t not in "MGT" or t == "", 0)):
    n, v, sd, p = eggerstat(loggroups(g, ms, ty), rng); log(i, "less precise gives bigger, fractional errors: " + nm, n, "mean pair pull", f"{v:.3g}", f"0+-{sd:.2g}", f"{p:.2g}")
for i, nm, ty in (("F07", "all quantities", None), ("F08", "masses only", lambda t: t == "M"), ("F09", "branching fractions only", B)):
    H = pairs(g, 15, ty); Z = {k: v.sum() / np.sqrt((v**2).sum()) for k, v in H.items()}
    mx = max(map(abs, Z.values())); T = []
    # null: each quantity's difference is as likely to be + as -
    for _ in range(2000): T.append(max(abs((rng.choice([-1, 1], len(v)) * v).sum()) / np.sqrt((v**2).sum()) for v in H.values()))
    b = sorted(Z, key=lambda k: -abs(Z[k]))[:5]
    log(i, "one experiment is always above another: " + nm, len(H), "largest head-to-head Z", f"{mx:.3g}", f"{np.mean(T):.3g}+-{np.std(T):.2g}", f"{(np.sum(np.array(T) >= mx) + 1) / 2001:.2g}", "; ".join(f"{k[0]}>{k[1]} {Z[k]:+.1f} n={len(H[k])} mean {H[k].mean():+.2f}" for k in b))
# newcomers against what was already published
yr, d, pk = [], [], []
for k, v in g.items():
    for i in range(2, len(v)):
        old = [r for r in v[:i] if r["year"] < v[i]["year"]]
        if len(old) < 2: continue
        m, s = wmean(np.array([r["x"] for r in old]), np.array([(r["ep"] + abs(r["en"])) / 2 for r in old])); e = v[i]["en"] if v[i]["x"] > m else v[i]["ep"]
        yr.append(v[i]["year"]); d.append((v[i]["x"] - m) / np.hypot(abs(e), s)); pk.append(particle(k))
yr = np.array(yr); d = np.array(d)
for a, b in ((1960, 1980), (1980, 1990), (1990, 2000), (2000, 2010), (2010, 2027)):
    j = (yr >= a) & (yr < b); print("   era", a, b, j.sum(), "robust sigma", round(np.median(np.abs(d[j])) / .6745, 2), "beyond3", round(np.mean(np.abs(d[j]) > 3), 3))
rho = stats.spearmanr(yr, np.abs(d)); log("F10", "new results' distance from the earlier average changes with year", len(d), "rank correlation", f"{rho.statistic:.3g}", "0", f"{rho.pvalue:.2g}")
if len(sys.argv) > 1:
    with open(sys.argv[1], "w", newline="") as fh: csv.writer(fh, lineterminator="\n").writerows(out)
