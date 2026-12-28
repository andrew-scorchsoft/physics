import json,sys,numpy as np
rs=[json.loads(l) for l in open(sys.argv[1])]
def ms(x): x=np.array(x,float); return "%9.3g(%.0e)"%(x.mean(),x.std(ddof=1)/len(x)**.5 if len(x)>1 else 0)
for k in sorted({(r["dim"],r["m2"],r["N"]) for r in rs}):
    q=[r for r in rs if (r["dim"],r["m2"],r["N"])==k]; print(k,"T %.1f"%q[0]["T"],"n=",len(q))
    for nm in q[0]["st"]:
        z=[r["st"][nm] for r in q]; print("  %-7s"%nm,*[a+ms([y[a] for y in z]) for a in ("wxx_all","wxx","q3","q4","wxx_c","c3","c4")])
        for a in [a for a in z[0] if a.startswith("det")]:
            print("          ",a,*[b+ms([y[a][b] for y in z]) for b in ("eps","clk3","dia3","clk4","dia4","c2","nint")])
