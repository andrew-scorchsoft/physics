from bvp import *
from scipy.optimize import minimize_scalar
r0=.7287;s,Y,p=start(r0*r0,.93,1,0)
def aa(l):
    global s,Y,p
    r=solve(1,0,lambda a,p:p[0]-l,s,Y,p);assert r.success;s,Y,p=r.x,r.y,r.p;return r.a
m=minimize_scalar(lambda l:-aa(l),bounds=(np.log(.45),np.log(.6)),method='bounded',options=dict(xatol=1e-5));print('vacuum amax BVP',-m.fun,np.exp(m.x/2))
for x,b,al in [(1.3,100,[.95,.98,1.0,1.004,1.0055,1.006,1.0061,1.00615,1.00617]),(1.2,30,None),(1.05,100,None),(1.05,107.8,None)]:
    tr=trace(x,b)
    if al is None:
        i=np.where(tr[:,3]>1e-5)[0][-1]; ae=tr[-1,2]
        al=[tr[i,2]+(ae-tr[i,2])*q for q in (.5,)] if False else None
        # near end: control by outer length instead
        s,Y,p=start(tr[i,0],tr[i,1]/x,x,b)
        for dL in [0,1,2,4,8]:
            L0=p[2] if dL==0 else L0
            r=solve(x,b,lambda a,p:p[2]-(L0+dL),s,Y,p,1e-7);
            if not r.success: print('fail',x,b,dL,r.message);break
            s,Y,p=r.x,r.y,r.p;print(x,b,'L',round(p[2],3),'a',r.a,'R0',np.exp(p[0]),len(s),flush=True)
        print('  shooting end',ae);continue
    i=np.where(tr[:,2]>.9)[0][0];s,Y,p=start(tr[i,0],tr[i,1]/x,x,b)
    for at in al:
        r=solve(x,b,lambda a,p:a-at,s,Y,p,1e-7)
        if not r.success:print('fail',at,r.message);break
        s,Y,p=r.x,r.y,r.p;print(x,b,at,'L',p[2],'R0',np.exp(p[0]),len(s),flush=True)
    print('  shooting end',tr[-1,2])
