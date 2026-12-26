"""Run the whole list on the open half and write TESTS.csv."""
from tests import *; import sys, time
s = Half("open"); out = []; t = time.time()
for i, (d, f) in sorted(R.items()):
    q, null, p, e, n = f(s); p = pval(q, null) if p is None else p
    out.append((i, d, n, round(float(q), 4), float(f"{p:.3g}"), "simulated or shuffled" if null is not None else "chi-squared/normal", e)); print(i, f"{p:.4f}", e, n, f"{time.time()-t:.0f}s", flush=True)
LOCK = ["P11", "P19", "P21", "D12", "D14", "X01"]
t = pd.DataFrame(out, columns="id,question,n,statistic,p_open,null,effect".split(",")); t.insert(5, "p_open_times_45", (t.p_open*len(t)).clip(upper=1).map(lambda v: float(f"{v:.3g}"))); t["taken_to_hidden_half"] = t.id.isin(LOCK).map({True: "yes", False: "no"}); t.to_csv(HERE.parent/"TESTS.csv", index=False)
print("Pantheon+ chi2/dof", s.gp.chi2/s.gp.dof, "DES", s.gd.chi2/s.gd.dof, len(out))
