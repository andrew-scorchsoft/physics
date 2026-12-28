# fold.py var file.jl... : turning value of lam (a or q) from points near the fold, using lam and its slope dlam/ds against Phi
import json,sys,numpy as np
def pts(f):
    L=[json.loads(l) for l in open(f)]; D={}
    for d in L: D[d['k']]=d       # the last record per step is the regridded one
    return [D[k] for k in sorted(D)]
def fold(f,var,m=5):
    P=pts(f); v=np.array([d[var] for d in P]); x=np.array([d['Phimax'] for d in P]); t=np.array([d['tl'] for d in P]); K=np.array([d['Kmax'] for d in P])
    sc=np.where(np.sign(t[1:])!=np.sign(t[:-1]))[0]; out=[]
    for i in sc:
        a=max(0,i-1); b=min(len(P),i+3)
        r=[]
        for (a1,b1) in ((a,b),(i-1,i+2),(i,i+3)):
            if a1<0 or b1>len(P) or b1-a1<3: continue
            u=x[a1:b1]-x[i]; p=np.polyfit(u,v[a1:b1],len(u)-1); g=np.linspace(x[i]-x[i],x[i+1]-x[i],2001); w=np.polyval(p,g); j=np.argmin(w) if var=='rq' or t[i]*np.sign(1)<0 else np.argmax(w); lk=np.interp(g[j]+x[i],x[a1:b1],np.log(K[a1:b1])); r.append((w[j],g[j]+x[i],np.exp(lk)))
        out.append(r)
    return out,P
if __name__=='__main__':
    for f in sys.argv[2:]:
        o,P=fold(f,sys.argv[1]); print(f,'ny',P[-1]['ny'],P[-1]['nt'])
        for r in o: print('   ',[tuple(float('%.6g'%z) for z in q) for q in r])
