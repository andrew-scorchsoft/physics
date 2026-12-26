from editions import *
from scipy import stats
import sys, csv
rng = np.random.default_rng(SEED + 2); out = []
def log(i, name, n, stat, val, null, p, note=""):
    out.append([i, "PDG editions", name, n, stat, val, null, p, note]); print(i, name, "| n", n, "|", stat, val, "| null", null, "| p", p, note, flush=True)
ch, info = chains("open"); R = revisions(ch); q = np.array([r[3] for r in R]); sg = np.array([r[4] for r in R]); part = np.array([particle(r[0]) for r in R])
u, pi = np.unique(part, return_inverse=True)
w = np.median(np.abs(q)) / .6745; t = [np.median(np.abs(rng.standard_normal(len(q)))) / .6745 for _ in range(2000)]
log("E01", "typical size of revisions to PDG averages", len(q), "robust sigma", f"{w:.3g}", f"{np.mean(t):.3g}+-{np.std(t):.2g}", f"{(np.sum(np.array(t) >= w) + 1) / 2001:.2g}")
f3 = np.mean(np.abs(q) > 3); log("E02", "large revisions", len(q), "fraction beyond 3 sigma", f"{f3:.3g}", "0.0027", f"{stats.binomtest(int(np.sum(np.abs(q) > 3)), len(q), .0027).pvalue:.2g}")
def flip(v, n=4000):
    """sign flips by whole particle, to respect shared papers"""
    s = np.bincount(pi, v, len(u)); T = np.array([(rng.choice([-1, 1], len(u)) * s).sum() for _ in range(n)]); return (np.sum(np.abs(T) >= abs(s.sum())) + 1) / (n + 1)
v = np.clip(q, -4, 4) * sg
br = np.array([info[r[0]][0].startswith("B") for r in R])
log("E03", "averages shrink in size when revised", len(v), "mean size-revision (sigma)", f"{v.mean():.3g}", "0", f"{flip(v):.2g}")
log("E04", "same, branching fractions", int(br.sum()), "mean size-revision (sigma)", f"{v[br].mean():.3g}", "0", f"{flip(np.where(br, v, 0)):.2g}")
ms = np.array([info[r[0]][0] == "M" for r in R]); log("E05", "same, masses", int(ms.sum()), "mean size-revision (sigma)", f"{v[ms].mean():.3g}", "0", f"{flip(np.where(ms, v, 0)):.2g}")
gm = np.array([info[r[0]][0] == "G" for r in R]); log("E06", "same, widths", int(gm.sum()), "mean size-revision (sigma)", f"{v[gm].mean():.3g}", "0", f"{flip(np.where(gm, v, 0)):.2g}")
prod = []; pk = []
for a, b in zip(R, R[1:]):
    if a[0] == b[0] and a[2] == b[1]: prod.append(np.clip(a[3], -4, 4) * np.clip(b[3], -4, 4)); pk.append(particle(a[0]))
prod = np.array(prod); u, pi = np.unique(pk, return_inverse=True)
log("E07", "successive revisions go the same way (slow drift to the truth)", len(prod), "mean product of consecutive revisions", f"{prod.mean():.3g}", "0", f"{flip(prod):.2g}")
S = np.array([r[6] for r in R]); lo = np.abs(q[S <= 1.01]); hi = np.abs(q[S > 1.01])
log("E08", "quantities already flagged as inconsistent move more", len(q), "median |revision| flagged/unflagged", f"{np.median(hi):.3g}/{np.median(lo):.3g}", "equal", f"{stats.mannwhitneyu(hi, lo).pvalue:.2g}")
yr = np.array([r[2] for r in R]); rho = stats.spearmanr(yr, np.abs(q)); log("E09", "revisions getting better or worse with time", len(q), "rank correlation year, |revision|", f"{rho.statistic:.3g}", "0", f"{rho.pvalue:.2g}")
# CP asymmetries, current averages
c = sqlite3.connect(os.path.join(D, "pdg/all26.sqlite")); sp = pdg_split(); zz = []
for i, d, x, ep, en, S in c.execute("select p.pdgid,p.description,d.value,d.error_positive,d.error_negative,d.scale_factor from pdgdata d join pdgid p on p.id=d.pdgid_id where d.edition='2026' and d.value_type in ('AC','FC') and p.description like 'A(CP)%' and d.value is not null and d.error_positive>0 group by p.pdgid"):
    if sp[particle(i)] == "open": zz.append(x / ((ep + abs(en)) / 2))
zz = np.array(zz); 
log("P22", "matter-antimatter asymmetries lean one way", len(zz), "fraction positive", f"{np.mean(zz > 0):.3g}", "0.5", f"{stats.binomtest(int(np.sum(zz > 0)), len(zz)).pvalue:.2g}", "replaces first attempt, whose filter matched only 1 row")
k = zz[np.abs(zz) < 4]; w = np.median(np.abs(k)) / .6745; t = np.array([np.median(np.abs(rng.standard_normal(len(k)))) / .6745 for _ in range(4000)])
log("P23", "spread of small matter-antimatter asymmetries", len(k), "robust sigma about zero", f"{w:.3g}", f"1+-{t.std():.2g}", f"{(np.sum(np.abs(t - t.mean()) >= abs(w - t.mean())) + 1) / 4001:.2g}", "replaces first attempt")
if len(sys.argv) > 1:
    with open(sys.argv[1], "w", newline="") as fh: csv.writer(fh, lineterminator="\n").writerows(out)
