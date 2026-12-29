"""usage: stats.py runfile rho Tmax [every]. Noise = sd over webs about the web mean. Signal = envelope of the true wave (blurred)."""
import numpy as np, sys, os
O='./runs/'  # where the raw runs go; they aren't kept in the repo
from blur import envelope
F={'const':(0,4,None,3),'switch':(1,5,8,3),'drift':(2,6,9,3),'wall':(3,7,10,0)}
def load(fn):
    a=[l.split() for l in open(fn)]; a=[x for x in a if len(x)==14]; a=np.array(a,float); return a[:len(a)]
def table(fn,r,T,every=1.,out=sys.stdout):
    a=load(fn); P=lambda *z:print(*z,file=out)
    webs=int(a[:,0].max()); a=a[a[:,0]<webs]
    P(f"## {os.path.basename(fn)} density {r} (Ml={float(r)**-.25:.3f}), {webs} webs")
    Ts=np.unique(a[:,1]); Ts=Ts[np.abs(Ts/every-np.round(Ts/every))<1e-9]
    for case,(f,s,x,_) in F.items():
        av=None; 
        if case!='wall': av=np.loadtxt(O+f"avg_r{r}_T{T}_{case}.txt"); td,tr=av[:,0],av[:,1]
        else:
            w=np.loadtxt(O+f"wall_T{T}.txt"); td,tr=w[:,0],w[:,1]
        env=envelope(td,tr,1.2)
        P(f"-- {case}: blurred | T true envelope | FROZEN mean+-se predicted noise(+-) err/env noise/env med/rms top5% | STEP mean predicted noise noise/env | FIXED noise/env | POINT frozen rms, step rms")
        for t in Ts:
            b=a[(a[:,1]==t)&(a[:,2]==0)][:,3:]; p=a[(a[:,1]==t)&(a[:,2]==1)][:,3:]; n=len(b); i=np.argmin(abs(td-t)); e=env[i]
            def st(z): 
                m=z.mean(); d=(z-m)**2; v=d.mean(); return m,z.std()/n**.5,v**.5,.5*v**-.5*d.std()/n**.5,np.median(np.abs(z-m))/v**.5,np.sort(d)[-max(1,n//20):].sum()/d.sum()
            m,se,sd,dsd,md,tp=st(b[:,f]); sm,sse,ssd,sdsd,_,_=st(b[:,s]); fx=st(b[:,x])[2]/e if x else float('nan')
            ex=(av[i,3],av[i,4]) if av is not None else (float('nan'),)*2
            P(f"{t:5.1f} {tr[i]:+.5f} {e:.5f} | {m:+.5f}+-{se:.5f} {ex[0]:+.5f} {sd:.5f}+-{dsd:.5f} {np.sqrt(np.mean((b[:,f]-tr[i])**2))/e:6.2f} {sd/e:6.2f} {md:.2f} {tp:.2f} | {sm:+.4f}+-{sse:.4f} {ex[1]:+.4f} {ssd:.4f} {ssd/e:7.2f} | {fx:6.2f} | {np.sqrt(np.mean(p[:,f]**2)):.4f} {np.sqrt(np.mean(p[:,s]**2)):.4f}")
if __name__=="__main__": table(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]) if len(sys.argv)>4 else 1.)
