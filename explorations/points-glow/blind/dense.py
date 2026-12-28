"""Method 1: dense exact spectral W. usage dense.py dim m2 N seeds out.jsonl
Writes per-sprinkling windowed rate sums q_k=sum g g ReW^k/sum g^2, diag part, tadpole parts, W_xx stats."""
from glow import *; import sys, json, time
dim=int(sys.argv[1]); m2=float(sys.argv[2]); N=int(sys.argv[3]); s0,s1=map(int,sys.argv[4].split(":")); out=sys.argv[5]
# dim=5 means: 4D sprinkling in a box, height T, sides T/ASP (links defined by the points present; no convexity cut)
DD=4 if dim==5 else dim; VC=0. if dim==5 else 60.; ASP=float(sys.argv[6]) if len(sys.argv)>6 else 1.
for s in range(s0,s1):
    r=np.random.default_rng([dim,N,s]); t0=time.time()
    X,T=diamond(dim,N,r) if dim!=5 else box4(N,r,ASP); R,D,lam=SJ(KA(upper(X,DD,VC),DD,m2)); n=len(X)
    w=np.diag(R).copy(); G=windows(X,T,DD); names=list(G); M=np.array([G[a] for a in names]).T; S2=(M**2).sum(0)
    rec=dict(dim=dim,m2=m2,N=N,n=n,seed=s,T=T,lam2=float((lam**2).mean()),lam4=float((lam**4).mean()),lam1=float(lam.mean()),lammax=float(lam[-1]),win={})
    off=abs(R-np.diag(w)); rec["maxoff"]=float(off.max()); rec["meanmaxoff"]=float(off.max(1).mean()); del off
    full={k:((M*(rew(R,D,k)@M)).sum(0)/S2) for k in (1,2,3,4)}
    Mw=M*w[:,None]; t1=(Mw*(R@Mw)).sum(0)/S2; t2=(Mw*(rew(R,D,2)@Mw)).sum(0)/S2
    for i,a in enumerate(names):
        g2=M[:,i]**2
        rec["win"][a]=dict(S2=float(S2[i]),q=[float(full[k][i]) for k in (1,2,3,4)],d=[float((g2*w**k).sum()/S2[i]) for k in (1,2,3,4)],tad1=float(t1[i]),tad2=float(t2[i]))
    rec["sec"]=time.time()-t0
    open(out,"a").write(json.dumps(rec)+"\n")
