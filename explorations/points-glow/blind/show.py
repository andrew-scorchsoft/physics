import json,sys,numpy as np
f=sys.argv[1]; wins=sys.argv[2].split(","); rs=[json.loads(l) for l in open(f)]
keys=sorted({(r["dim"],r["m2"],r["N"]) for r in rs})
def ms(x): x=np.array(x); return "%9.4g(%.1e)"%(x.mean(),x.std(ddof=1)/len(x)**.5 if len(x)>1 else 0)
for a in wins:
    print("==",a)
    print("  dim m2 N T #| <Wxx> | q3 diag3 | q4 diag4 | tad1 tad2 | lam2 lam4/lam2^2 maxoff")
    for k in keys:
        q=[r for r in rs if (r["dim"],r["m2"],r["N"])==k]; w=[r["win"][a] for r in q]
        print(k,"%.2f"%q[0]["T"],len(q),"|",ms([x["d"][0] for x in w]),"|",ms([x["q"][2] for x in w]),ms([x["d"][2] for x in w]),"|",ms([x["q"][3] for x in w]),ms([x["d"][3] for x in w]),"|",ms([x["tad1"] for x in w]),ms([x["tad2"] for x in w]),"|",ms([x["lam2"] for x in q]),ms([x["lam4"]/x["lam2"]**2 for x in q]),"%.3g"%np.mean([x["maxoff"] for x in q]), "%.1fs"%q[0]["sec"])
