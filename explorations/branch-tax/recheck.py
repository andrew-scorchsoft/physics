"""Main agent's separate check of test 2 at 56 qubits: weighted straight line through -ln(success) against gates."""
import csv, math, os, random
from collections import defaultdict
here=os.path.dirname(os.path.abspath(__file__)); rows=defaultdict(list)
for r in csv.DictReader(open(os.path.join(here,"counts_mirror.csv"))):
    if r["N"]=="56": rows[int(r["G"])].append((int(r["shots"]),int(r["correct"])))
def slope(d):
    S=Sx=Sy=Sxx=Sxy=0
    for G,v in d.items():
        n=sum(a for a,_ in v); k=sum(b for _,b in v); p=k/n; w=n*p/(1-p); y=-math.log(p)
        S+=w; Sx+=w*G; Sy+=w*y; Sxx+=w*G*G; Sxy+=w*G*y
    return (S*Sxy-Sx*Sy)/(S*Sxx-Sx*Sx)
for G,v in sorted(rows.items()): print("gates",G,"circuits",len(v),"right answers %.3f"%(sum(b for _,b in v)/sum(a for a,_ in v)))
random.seed(2); b=[slope({G:random.choices(v,k=len(v)) for G,v in rows.items()}) for _ in range(2000)]
m=sum(b)/len(b); print("error per gate %.5f +- %.5f"%(slope(rows),(sum((x-m)**2 for x in b)/len(b))**.5))
