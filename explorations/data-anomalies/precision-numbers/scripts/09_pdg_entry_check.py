"""One PDG 2026 entry is stored 100 times too big, and it fed into the average."""
from common import *
r = groups(pdg_rows())["S042R16"]
def avg(v):
    x = np.array([a["x"] for a in v]) * 1e5; ep = np.array([a["ep"] for a in v]) * 1e5; en = np.array([abs(a["en"]) for a in v]) * 1e5; s = (ep + en) / 2
    m, e = wmean(x, s)
    for _ in range(30): s = side_err(x, ep, en, m); m, e = wmean(x, s)
    k = s < 3 * len(x)**.5 * e            # PDG rule: very imprecise results are left out of the scale factor
    mk, _ = wmean(x[k], s[k]); S = max(1, (((x[k] - mk)**2 / s[k]**2).sum() / (k.sum() - 1))**.5); return m, e * S, S
f = lambda t: "%.3f +- %.3f  S=%.2f  (units of 1e-5)" % t
print("as stored        ", f(avg(r)))
print("without the entry", f(avg([a for a in r if not a["doc"].startswith("ADACHI")])))
print("entry divided 100", f(avg([dict(a, x=a["x"]/100, ep=a["ep"]/100, en=a["en"]/100) if a["doc"].startswith("ADACHI") else a for a in r])))
c = sqlite3.connect(os.path.join(D, "pdg/all26.sqlite"))
for e in c.execute("select edition,value_type,value*1e5,error_positive*1e5,scale_factor from pdgdata where pdgid='S042R16' and edition in ('2025','2026')"): print("PDG", e)
print("\nother averaged entries that miss the PDG average by a clean power of ten:")
A = dict(c.execute("select pdgid,value from pdgdata where edition='2026' and value_type in ('AC','FC') and value is not null and error_positive>0"))
for r in pdg_rows():
    a = A.get(r["id"])
    if not a or not r["ep"] or r["lim"] or not r["used"] or r["x"] * a <= 0: continue
    l = np.log10(r["x"] / a); n = round(l)
    if n and abs(l - n) < .08 and abs(r["x"]) / r["ep"] > 4 and abs(r["x"] - a) > 8 * r["ep"]: print(r["id"], r["desc"][:50], r["doc"], r["x"], "average", a)
