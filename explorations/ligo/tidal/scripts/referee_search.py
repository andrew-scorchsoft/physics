"""Referee's search: least Lambda(1.4) with cs2<=s and a stable star of >=2 Msun, any number of jumps.
usage: referee_search.py mode s nt K seed   mode: fast|slow|post (post = heaviest star on a branch after the 2 Msun one)"""
import sys
from referee_star import *
from scipy.optimize import differential_evolution
MT,MMAX=1.4,2.0
def scan(arr,ns=8,n=18,dense=1):
    """stars on a grid that hugs every transition"""
    hb=[q.h0 for q in arr if q.type==1]; g=[]
    if arr[0].type==0: g.append(np.linspace(max(.04,.5*hb[0]),hb[0]*(1-1e-7),8*dense))
    for i,h0 in enumerate(hb):
        h1=hb[i+1] if i+1<len(hb) else h0+1.0
        t=np.linspace(0,1,n*dense)**2.0
        g.append(h0+(h1-h0)*np.clip(t,1e-4,1-1e-7))
    hc=np.unique(np.concatenate(g)); hc=hc[(hc>1e-3)&(hc<3)]; return hc,seq(arr,hc,ns)
def summary(arr,col=4,mt=MT,**k):
    hc,o=scan(arr,**k); M=o[:,0]; ok=(o[:,col]==0)&np.isfinite(o[:,2])&(o[:,2]>1)&(M*MS/o[:,1]<.355)
    if col==4: ok&=np.gradient(M,hc)>-1e-6   # turning-point test as well as the mode count
    mm=M[ok].max() if ok.any() else 0.
    best=np.inf; near=9.
    if ok.any(): near=np.abs(M[ok]-mt).min()
    for i in range(len(hc)-1):
        if ok[i] and ok[i+1] and (M[i]-mt)*(M[i+1]-mt)<=0 and M[i]!=M[i+1]:
            f=(mt-M[i])/(M[i+1]-M[i]); best=min(best,np.exp(np.log(o[i,2])*(1-f)+np.log(o[i+1,2])*f))
    # heaviest star on a stable run that starts after an unstable gap following a >=2 star
    post=0.;seen=False;gap=False
    for i in range(len(hc)):
        if ok[i] and M[i]>=MMAX: 
            if gap: post=max(post,M[i])
            seen=True
        elif not ok[i] and seen: gap=True
        elif ok[i] and gap: post=max(post,M[i])
    return mm,best,near,post
def decode(x,s,first=True):
    K=len(x)//3; segs=[]
    for i in range(K):
        de=0. if x[3*i]<0 else 10**(x[3*i]*3.7)-1      # 0..5000
        si=s*min(1.,max(1e-3,x[3*i+1])); dp=10**(-1+4*x[3*i+2]); segs.append((de,si,dp))
    return segs
if __name__=="__main__":
    mode,s,nt,K,seed=sys.argv[1],eval(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
    lp,G1=(float(sys.argv[6]),float(sys.argv[7])) if len(sys.argv)>7 else (34.384,3.005)
    base=crust(lp,G1,nt) if nt>0 else None
    col=5 if mode=="slow" else 4
    def f(x):
        try: mm,b,near,post=summary(build(base,decode(x,s)),col)
        except Exception: return 1e3
        if not np.isfinite(mm): return 1e3
        pen=50*max(0,MMAX-mm)
        if mode=="post": return pen-post
        return pen+(np.log(b) if np.isfinite(b) else 10+near)
    bd=[(-.15,1),(.3,1.6),(0,1)]*K
    r=differential_evolution(f,bd,popsize=int(os.environ.get("POP",10)),maxiter=int(os.environ.get("IT",150)),seed=seed,tol=1e-7,polish=False,mutation=(.4,1.1),recombination=.8,init="latinhypercube")
    segs=decode(r.x,s); a=build(base,segs); 
    print(mode,f"s={s:.3f} nt={nt} K={K} seed={seed} lp={lp} f={r.fun:.4f} nfev={r.nfev}",
      "Mmax,Lam,near,post(fine)=",np.round(summary(a,col,ns=30,n=300),4),"segs",[(round(d,1),round(q,3),round(p,1)) for d,q,p in segs],flush=True)
