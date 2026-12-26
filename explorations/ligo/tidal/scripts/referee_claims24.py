"""Referee: claims 1 (free search at any mass), 2 and 4 (second-branch star sitting at its own maximum mass)."""
from referee_two import *
from scipy.optimize import brentq, minimize_scalar, differential_evolution
def top(arr):
    h0=arr[len(arr)-1].h0; hc=h0+np.geomspace(1e-3,1.4,160); o=seq(arr,hc,12); m=o[:,0]
    k=np.where((np.diff(m)>0)&(hc[1:]>h0+.02))[0]
    if len(k)==0: return 0,0
    i=min(k[-1]+1,len(hc)-2); f=lambda h:-seq(arr,[h],16)[0,0]; r=minimize_scalar(f,bounds=(hc[i-1],hc[i+1]),method="bounded",options=dict(xatol=1e-7)); s=seq(arr,[r.x*(1-1e-5)],30)[0]
    return s[0],s[2]
def lam(M,s,nt,de1):
    base=crust(nt=nt) if nt else None; p=pcrit(base,de1,s)
    if p is None: return None
    ds=np.geomspace(300,200000,40); prev=None
    for d in ds:
        t=top(build(base,[(de1,s,p),(d,s,1)]))
        if prev and prev[1][0]>=M>t[0]>0:
            d=brentq(lambda d:top(build(base,[(de1,s,p),(d,s,1)]))[0]-M,prev[0],d,rtol=1e-6); return round(top(build(base,[(de1,s,p),(d,s,1)]))[1],3),round(d),round(p,1)
        prev=(d,t) if t[0]>0 else None
for M,s,nt in ((1.4,1.,1.),(1.4,.5,1.),(1.4,1.,2.),(.9,1.,1.1),(.9,1.,1.),(1.4,1.,0.),(.5,1.,0.),(.45,1/3,1.)):
    r=[(lam(M,s,nt,d),d) for d in ((0,30,100,200) if nt else (50.,120.,250.))]; r=[x for x in r if x[0]]; print("M",M,"s %.2f nt %.2f"%(s,nt),"least (Lam, jump, p_t), first jump:",min(r) if r else None,flush=True)
def g(x,s,K):
    segs=[(100.,s*min(1,x[0]),100*10**x[1])]+[(0. if x[2+3*i]<0 else 100*(10**x[2+3*i]-1),s*min(1,x[3+3*i]),100*10**x[4+3*i]) for i in range(K)]
    a=build(None,segs); hh=[q.h0 for q in a]+[a[len(a)-1].h0+1.3]; hc=np.unique(np.concatenate([u+(v-u)*np.linspace(1e-3,1,18)**1.5 for u,v in zip(hh[:-1],hh[1:])])); hc=hc[hc>.02]; o=seq(a,hc,12); ok=(o[:,4]==0)&(o[:,2]>.05); return np.log(o[ok,2].min()) if ok.any() else 20.
for s in (1/3,1.):
    for sd in (1,2):
        r=differential_evolution(g,[(.3,1.5),(-2.5,2)]+[(-.5,2.5),(.3,1.5),(-2,2.5)]*2,args=(s,2),popsize=8,maxiter=60,seed=sd,polish=False); print("claim 1 free search s %.3f seed %d least Lambda %.4f"%(s,sd,np.exp(r.fun)),flush=True)
