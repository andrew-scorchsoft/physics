"""Referee 2: try to beat the one-jump cap with general matter. Between nt and the M0 star: k1 pieces of slope s*u (u<=1) with jumps between.
Beyond the big jump: k2 pieces of slope s*u with jumps. Objective: dlnM/dlnp_c of the 1.4-sun star beyond the big jump (fast rule).
NARROW=1: random start, core depth 0.17 to 0.67 in h, which avoids a flat false basin at huge jumps. Without it the start includes the plain family.
usage: referee2_general.py model nt s k1 k2 seed"""
from referee2_crit import *
from scipy.optimize import differential_evolution
from math import inf
def build(x,model,nt,s,k1,k2,Mt=2.):
    E=EOS(model,nt); i=0; p=E.p
    for j in range(k1-1):
        dlp,u,q=x[i:i+3]; i+=3; p=p*exp(dlp)
        if q>.02: E.jump(q*q*.3)
        E.css(s*max(u,.01),p1=p)
    if x[i]>.02: E.jump(x[i]**2*.3)
    u=max(x[i+1],.01); i+=2; T=E.copy().css(s*u); h=reach(T,Mt)
    if h is None or h<=E.h: return None
    E.css(s*u,h1=h); return E,x[i:]
def far(E,y,s,k2,de,pt):
    T=E.copy().jump(de); p=pt; i=0
    for j in range(k2-1):
        dlp,u,q=y[i:i+3]; i+=3; p=p*exp(dlp); T.css(s*max(u,.01),p1=p)
        if q>.02: T.jump(q*q*3)
    return T.css(s*max(y[i],.01))
def obj(x,model,nt,s,k1,k2,full=False):
    try:
        b=build(x,model,nt,s,k1,k2)
        if b is None: return 5.
        E,y=b; dh=exp(y[0]); y=y[1:]; pt=E.p; hc=E.h+dh
        f=lambda l:far(E,y,s,k2,exp(l),pt).star(hc)['M']-1.4
        if f(-7)<0 or f(5)>0: return 4.
        de=exp(brentq(f,-7,5,xtol=1e-10)); T=far(E,y,s,k2,de,pt); S=T.star(hc)
        a,c=T.star(hc-2e-4),T.star(hc+2e-4); v=log(c['M']/a['M'])/log(c['p']/a['p'])
        if full: return v,S,E,T,de,hc
        # a rise must restabilise the star (M min with R falling), not be the high-density spiral
        return -v if (c['R']<a['R'] and S['nodes']<=1 and not(v>0 and S['nodes'])) else 2.+abs(v)
    except (TypeError,ValueError,OverflowError): return 6.
if __name__=='__main__':
    model=sys.argv[1]; nt,s=map(float,sys.argv[2:4]); k1,k2,seed=map(int,sys.argv[4:7])
    bd=[(.05,2.),(.02,1),(0,1)]*(k1-1)+[(0,1),(.02,1)]+[(-1.75,-.4) if os.environ.get('NARROW') else (-3.5,.2)]+[(.05,1.5),(.02,1),(0,1)]*(k2-1)+[(.02,1)]
    x0=[.5,1,0]*(k1-1)+[0,1,log(.24*(.394/s)**-1)]+[.3,1,0]*(k2-1)+[1]
    r=differential_evolution(obj,bd,args=(model,nt,s,k1,k2),seed=seed,popsize=8,maxiter=int(os.environ.get('IT',45)),tol=1e-9,polish=False,x0=None if os.environ.get('NARROW') else x0)
    b=r.x
    for _ in range(3):
        q=__import__('scipy.optimize',fromlist=['minimize']).minimize(lambda z:obj(np.clip(z,[a for a,_ in bd],[c for _,c in bd]),model,nt,s,k1,k2),b,method='Nelder-Mead',options=dict(maxiter=700,xatol=1e-7,fatol=1e-10)); b=np.clip(q.x,[a for a,_ in bd],[c for _,c in bd])
    v=obj(b,model,nt,s,k1,k2,True); print(model,nt,s,k1,k2,seed,'dlnM/dlnp_c max %.6f'%v[0],'nodes',v[1]['nodes'],'F>0',v[1]['F']>0,'M0 star p',v[2].p,'de',v[4],'x',np.round(b,3),flush=True)
