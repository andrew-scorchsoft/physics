"""Combine dense (method 1) and Lanczos (method 2) data: tables, local exponents, fits."""
import json,numpy as np,os
from scipy.optimize import curve_fit
def L(f): return [json.loads(l) for l in open(f)] if os.path.exists(f) else []
de=L("dense.jsonl"); la=L("lan.jsonl")
def tab(dim,m2,win,method):
    out={}
    src=de if method=="dense" else la
    for r in src:
        if r["dim"]!=dim or r["m2"]!=m2: continue
        w=r["win"].get(win); 
        if w is None: continue
        v=[w["d"][0],w["q"][2],w["d"][2],w["q"][3],w["d"][3]] if method=="dense" else [w["mean"][i] for i in (5,3,7,4,8)]
        out.setdefault((r["N"],r["T"]),[]).append(v)
    return {k:(np.mean(v,0),np.std(v,0,ddof=1)/len(v)**.5 if len(v)>1 else np.full(5,np.nan),len(v)) for k,v in sorted(out.items())}
if __name__=="__main__":
  for dim,m2 in ((4,0),(4,.25),(4,1.),(2,0),(2,.04),(2,.25),(2,1.)):
    for win in ("gauss.1","cos4","sharp_half","sharp_full"):
        rows=[]
        for me in ("dense","lanczos"):
            t=tab(dim,m2,win,me)
            for k,v in t.items(): rows.append((k[1],k[0],me,v))
        if not rows: continue
        rows.sort(key=lambda z:(z[0],z[2])); print(f"\n## D={dim} m2={m2} window={win}   (rho=1; rate/V = g^2 q_k/k!)\n| N | T | method | n | W_xx | q3 | diag3 | q4 | diag4 | exponent q3 | q4 |"); prev=None
        for T,N,me,(m,s,n) in rows:
            e="| |"
            if prev and T>prev[0]*1.01: e="| %.2f | %.2f |"%tuple(np.log(m[i]/prev[1][i])/np.log(T/prev[0]) if m[i]>0 else np.nan for i in (1,3))
            print(f"| {N} | {T:.1f} | {me} | {n} | "+" | ".join("%.4g +- %.1g"%z for z in zip(m,s))+" "+e)
            if prev is None or T>prev[0]*1.01: prev=(T,m)
        # fits
        TT=np.array([r[0] for r in rows]);M=np.array([r[3][0] for r in rows]);S=np.array([r[3][1] for r in rows]); ok=np.isfinite(S[:,0])&(S[:,0]>0)&(M[:,1]>0); TT,M,S=TT[ok],M[ok],S[ok]
        if len(TT)<4: continue
        x=TT if dim==4 else np.log(TT); nm="T" if dim==4 else "ln T"
        p,c=curve_fit(lambda x,a,b:a*x+b,x,M[:,0],sigma=np.maximum(S[:,0],.003*M[:,0])); print("  fit W_xx = %.4f(%.4f) %s + %.4f(%.4f)"%(p[0],c[0,0]**.5,nm,p[1],c[1,1]**.5))
        big=TT>=np.sort(np.unique(TT))[-4]
        for i,k in ((0,0),(1,3),(3,4)):
            sg=np.maximum(S[big,i]/M[big,i],.01); p,c=np.polyfit(np.log(TT[big]),np.log(M[big,i]),1,w=1/sg,cov="unscaled"); print("  power law, 4 largest sizes, %s: T^%.2f(%.2f)"%({0:"W_xx",3:"q3",4:"q4"}[k],p[0],c[0,0]**.5))
