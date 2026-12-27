"""How long a window is needed? Volume-only theory carried to T=26 l_k (n_k = 60,000), same source and tube as curve.py."""
import curve,numpy as np,os; curve.TM=26.
_r=curve.ba
def rhat(k):
    fn=os.environ["KZ_CACHE"]+f"/rhatL_{k}.npy"
    if not os.path.exists(fn): b,a=_r(k); tau=np.arange(1,5301)*.005; np.save(fn,a*curve.green(tau,b,a,None))
    v=np.load(fn); v=np.r_[v[0],v]; return lambda s2:np.where(s2>0,np.interp(np.sqrt(np.maximum(s2,0)),np.arange(len(v))*.005,v),0.)
curve.rhat=rhat
for k in ("K5","K7"):
    for eps in (.03,.01):
        o=curve.run(k,eps,((1.5,.125),),h=.0417,nz=250,ny=1500,kmax=24.,dk=.1); t=o["t"]; cs=np.arange(3.125,25.5,1.25); W=lambda x:np.array([np.sqrt((x[(t>=c-.625)&(t<c+.625)]**2).mean()) for c in cs])
        tube=W(np.hypot(o["mean_1.5"],o["sd_1.5"])); el=W(o["el_1.5"])
        f=lambda y,lo:next((c+.625 for i,c in enumerate(cs) if i>2 and np.polyfit(cs[:i+1],np.log(y[:i+1]),1)[0]>0),None)
        nk=lambda T:"%.0f"%(np.pi/24*(T+1.)**4) if T else ">70000"
        print(k,"eps",eps,"| lowest window: element %.1f, tube %.1f"%(cs[el.argmin()],cs[tube.argmin()]),"| fitted slope from 3.1 turns positive when window ends at: element",f(el,0),"tube",f(tube,0),"-> n_k about",nk(f(el,0)),nk(f(tube,0)),"| late slope 20-25: element %+.3f tube %+.3f"%tuple(np.polyfit(cs[-5:],np.log(y[-5:]),1)[0] for y in (el,tube)))
        print("   tube:"," ".join("%.1e"%x for x in tube)); print("   elem:"," ".join("%.1e"%x for x in el))
