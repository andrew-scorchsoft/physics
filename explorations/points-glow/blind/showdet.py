"""Detector summary. 2D massive, region/packet/window/mass all scaled with T, so N scaling at fixed shape: shot noise ~N, coherent (momentum-conserving smooth) emission ~N^2."""
import json,numpy as np
rs=[json.loads(l) for l in open("det.jsonl")]
for dim in (2,4):
    A=[]
    for N in sorted({r["N"] for r in rs if r["dim"]==dim}):
        q=[r for r in rs if r["dim"]==dim and r["N"]==N]; v=np.array([[r["eps"],r["c2"]]+r["vals"] for r in q]); m=v.mean(0); s=v.std(0,ddof=1)/len(q)**.5
        print(f"D={dim} N={N} n={len(q)} | dark {m[0]:.3f}({s[0]:.3f}) c2 {m[1]:.4g}({s[1]:.1g}) | clicks phi3 {m[2]:.4g}({s[2]:.2g}) shot-only {m[4]:.4g} | phi4 {m[3]:.4g}({s[3]:.2g}) shot-only {m[5]:.4g} | phi4 clicks/(c2 Wxx^3/6)={(v[:,3]/v[:,5]).mean():.3f} | Wxx {m[6]:.3f}")
        A.append([N,*m,*s])
    A=np.array(A); x=np.log(A[:,0])
    for n,i in (("dark",1),("phi3",3),("phi4",4),("phi3 shot",5),("phi4 shot",6),("c2",2)):
        p,c=np.polyfit(x,np.log(A[:,i]),1,w=A[:,i]/A[:,i+7],cov="unscaled") if len(x)>2 else (np.polyfit(x,np.log(A[:,i]),1),np.zeros((2,2))); print("   exponent in N: %s %.2f(%.2f)"%(n,p[0],c[0,0]**.5))
