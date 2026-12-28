# adaptive continuation in (D,x) for the slow-mode-free family
from three import F,newton,nu2,P
import numpy as np,sys
def cont(D0,x0,u0,D1,x1,dt=.02,seq=(9,11,13,15),verb=False):
    t=0.;h=dt;hist=[(0.,u0)]
    while t<1-1e-12:
        h=min(h,1-t); T=t+h; D=D0+(D1-D0)*T; x=x0+(x1-x0)*T
        g=hist[-1][1] if len(hist)<2 else hist[-1][1]+(hist[-1][1]-hist[-2][1])*h/(hist[-1][0]-hist[-2][0])
        for kT in seq:
            g=newton(D,D*x,g,kT)
            if g is None or abs(g[2]-hist[-1][1][2])>.1*hist[-1][1][2]: g=None;break
        if g is None:
            h/=2
            if h<1e-7: return None,t
            continue
        t=T; hist.append((t,g)); h*=1.6
        if verb: print(t,g)
    return hist[-1][1],1.
def rep(D,x,u):
    s='D=%.4f x=%.5f '%(D,x)
    for kT in (13,15,17):
        v=newton(D,D*x,u,kT); s+=' kT%d: '%kT+('none' if v is None else 'f0=%.6f qb0=%.6f r=%.6f'%tuple(v))
        if v is not None: u=v
    print(s,'nu2=%.5f rBF-check'%nu2(D,D*x,u[2]),flush=True); return u
if __name__=='__main__':
    u=newton(8.,8.16,np.array([.2836933,6.702724,.706741]),15)
    b=u
    for x in (1.01,1.005,1.0,.98,.96):
        b2,t=cont(8.,1.02 if x==1.01 else xp,b,8.,x,.02); 
        if b2 is None: print('stop',x,t); break
        b=rep(8.,x,b2); xp=x
    b,t=cont(8.,1.02,u,8.,1.05,.01); print('1.05',t); 
    if b is not None: rep(8.,1.05,b)
    b,t=cont(8.,1.02,u,10.,1.02,.01); v=rep(10.,1.02,b)
    D=1.5+np.sqrt(102.25); w,t=cont(10.,1.02,v,D,1.02,.01); w=rep(D,1.02,w); xp=1.02
    for Q in (.60,.62,.65):
        w2,t=cont(D,xp,w if Q==.60 else w3,D,20*Q/D,.02)
        if w2 is None: print('stop',Q,t); break
        w3=rep(D,20*Q/D,w2); r=w3[2]; print('   paper q=%.3f r*=%.5f M*=%.4f'%(Q,r,10*(r+2*r**3))); xp=20*Q/D
    xp=1.02; w3=w
    for Q in (.59,.58,.57,.56,.558):
        w2,t=cont(D,xp,w3,D,20*Q/D,.02)
        if w2 is None: print('stop',Q,t); break
        w3=rep(D,20*Q/D,w2); r=w3[2]; print('   paper q=%.3f r*=%.5f M*=%.4f'%(Q,r,10*(r+2*r**3))); xp=20*Q/D
