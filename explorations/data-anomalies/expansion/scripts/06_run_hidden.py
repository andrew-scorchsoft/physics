"""Run the six locked claims once on the hidden half. Refuses to run twice."""
from tests import *; from scipy import stats
OUT = HERE.parent/"HIDDEN.csv"
if OUT.exists(): raise SystemExit("already run: the hidden half gets one look")
L = ["P11", "P19", "P21", "D12", "D14", "X01"]; s = Half("hidden"); out = []
for i in L:
    q, null, p, e, n = R[i][1](s); p = pval(q, null) if p is None else p
    if i == "D12":
        o = Half("open"); m = [h.des.c.groupby(h.sd).transform(lambda v: v-v.mean()).groupby(h.des.FIELD.str[:2]).mean() for h in (o, s)]; e += " | field pattern correlation with open half r=%.2f p=%.3f"%tuple(stats.pearsonr(*m))
    if i == "P21": e += " | lower-tail p used" ; 
    out.append((i, R[i][0], n, round(float(q), 4), float(f"{p:.3g}"), min(1, float(f"{p*45:.3g}")), min(1, float(f"{p*6:.3g}")), e)); print(out[-1])
pd.DataFrame(out, columns="id,question,n,statistic,p_hidden,p_times_45,p_times_6,effect".split(",")).to_csv(OUT, index=False)
