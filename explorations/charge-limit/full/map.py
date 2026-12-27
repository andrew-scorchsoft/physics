import numpy as np, sys, shoot as sh
from shoot import *
# family at fixed q: pseudo-arclength in (M0,h0,f0)
def fam(q,D,x0,amax=6,nmax=400,ds0=.02,dirn=1,sgn=None):
    m2=D*(D-3)
    def F(x):
        r=shoot(x[0],x[1],x[2],q,m2,D)
        return (np.array([1e2,1e2,0]),None) if r is None else (np.array([r[0],r[1],r[2]]),r)
    def jac(x):
        J=np.zeros((3,3)); 
        for i in range(3):
            h=1e-6*max(1e-2,abs(x[i])); xp=x.copy();xp[i]+=h;xm=x.copy();xm[i]-=h; J[:,i]=(F(xp)[0]-F(xm)[0])/(2*h)
        return J
    x=np.array(x0,float); J=jac(x); t=np.cross(J[0],J[1]); t/=np.linalg.norm(t); 
    if t[2]*dirn<0: t=-t
    out=[]; ds=ds0
    for k in range(nmax):
        y=x+ds*t; ok=False
        for it in range(8):
            f=F(y)[0]; J=jac(y); A=np.vstack([J[0],J[1],t]); b=-np.array([f[0],f[1],t@(y-x)-ds])
            try: dy=np.linalg.solve(A,b)
            except Exception: break
            if not np.all(np.isfinite(dy)) or np.abs(dy).max()>.5: break
            y=y+dy
            if np.abs(dy).max()<1e-9: ok=True;break
        if not ok:
            ds/=2
            if ds<1e-6: break
            continue
        tn=np.cross(J[0],J[1]); tn/=np.linalg.norm(tn); 
        if tn@t<0: tn=-tn
        x,t=y,tn; ds=min(ds*1.3,.05,0.15*x[0]); a=F(x)[0][2]
        r=shoot(x[0],x[1],x[2],q,m2,D); K=max(invariants(tt,yy,q,D)['K'] for tt,yy in zip(r[3].t,r[3].y.T) if tt<5)
        out.append((a,)+tuple(x)+(K,))
        if a>amax or abs(x[2])<1e-4 or K>1e12: break
    return out
if __name__=='__main__':
    D=2.; qq=float(sys.argv[1])
    # at a=0.7 / 1.0 known seeds from DeTurck for q=q_W: (0.65287717,0.78186305,f0=0.6510557); walk q
    x=np.array([.65287717,.78186305,.65105567]); 
    from scipy.optimize import fsolve
    cur=1.0
    while abs(cur-qq)>1e-9:
        st=np.sign(qq-cur)*min(.01,abs(qq-cur)); cur+=st
        x2,i,ok,m=fsolve(lambda y:(lambda r:[9,9] if r is None else [r[0],r[1]])(shoot(y[0],y[1],x[2],cur*D,D*(D-3),D)),x[:2],full_output=True,xtol=1e-11); 
        if ok!=1 : print('walk fail',cur,m)
        x[:2]=x2
    print('q/qW',qq,'seed',x)
    for d in (-1,1):
        o=fam(qq*D,D,x,dirn=d); st=max(1,len(o)//14)
        aa=np.array([r[0] for r in o]); print(' dir',d,'n',len(o),'a range',aa.min(),aa.max())
        for r in o[::st]+[o[-1]]: print('   a=%.5f M0=%.4f h0=%.4f phi0=%.4f K=%.4g'%r)
