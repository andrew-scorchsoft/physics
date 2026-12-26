"""Reproduce published numbers, then record the split (counts only)."""
from common import *
import json, sys
rows = pdg_rows(); g = groups(rows)
for k in ("S017T", "S126M"):
    v = g[k]; x = np.array([r["x"] for r in v]); s = np.array([(r["ep"] + abs(r["en"])) / 2 for r in v])
    m, e = wmean(x, s); chi = ((x - m)**2 / s**2).sum(); S = max(1, (chi / (len(x) - 1))**.5)
    print(k, "ours", round(m, 4), round(e * S, 4), "S", round(S, 2))
c = sqlite3.connect(os.path.join(D, "pdg/all26.sqlite"))
for k in ("S017T", "S126M"):
    print(k, "PDG ", c.execute("select value,error_positive,scale_factor from pdgdata where pdgid=? and edition='2026'", (k,)).fetchall())
for f in ("mass_exp.mas95", "mass03.txt", "mass12.txt", "mass16.txt", "mass20.txt"):
    a = ame(f); print(f, len(a), "measured", sum(not v[2] for v in a.values()), "Pb208", a.get((82, 126)), "C12", a.get((6, 6)), "U238", a.get((92, 146)))
sp = pdg_split(rows)
for h in ("open", "hidden"):
    ks = [k for k in g if sp[particle(k)] == h]
    print(h, "particles", sum(v == h for v in sp.values()), "quantities", len(ks), "measurements", sum(len(g[k]) for k in ks))
a = ame("mass20.txt")
for h in ("open", "hidden"): print(h, "nuclei", sum(tile_half(*k) == h and not v[2] for k, v in a.items()))
if len(sys.argv) > 1:
    sp = make_split(rows)  # note: the recorded file was drawn before twosign() was added to common.py
    json.dump(dict(seed=SEED, open=sorted(k for k, v in sp.items() if v == "open"), hidden=sorted(k for k, v in sp.items() if v == "hidden")), open(sys.argv[1], "w"))
