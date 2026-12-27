"""Numerical check of the one condition the trace-anomaly theorem needs (PROOF.md, condition H): H1 = n^2 dt/dn|_a + n sin 2t > 0 on the
outer layers (p<p1) of stars made of p=s(eps-1) up to p=x*eps, then p=x*eps. Also prints C and F=t-T0 at each surface.
Variational equations of (1) and (9) in explorations/all-caps/PROOF.md. State v,y,t and their derivatives in ln(central pressure)."""
import sys,numpy as np
from numpy import pi,exp,log,sin,cos,sqrt,arctan
from scipy.integrate import solve_ivp
def rhs(X,U,s,x,core):
    v,y,t,dv,dy,dt=U; rho=4*pi*exp(2*X); k=1/x if core else 1/s; z=y/x if core else rho+y/s
    def F(v,y,t,z):
        q=sqrt(1-2*v); a=(1+y-v)/q; n=(v+y)/q; g=n/q; P=2*y-n*n; N=P+z-v
        r=(1+2*y)*sin(t)**2+(1-2*n*n)*sin(t)*cos(t)+2*cos(t)**2
        return z-v,2*y-(y+z)*g,(r/a-N/n*sin(2*t))/q   # d/dx = (1/q) d/dtau
    f=np.array(F(v,y,t,z)); h=1e-20; dz=k*dy
    d=np.array([w.imag/h for w in F(v+1j*h*dv,y+1j*h*dy,t+1j*h*dt,z+1j*h*dz)])
    return np.concatenate([f,d])
def star(pc,s,x):
    p1=1/(1/x-1/s) if x<s else np.inf; ec=1+pc/s if x>=s else max(1+pc/s,pc/x); core=pc>p1; k=1/x if core else 1/s
    r0=1e-4/sqrt(ec); X0=log(r0); rho=4*pi*r0**2
    v0=rho*ec/3; y0=rho*(pc-2*pi/3*(ec+pc)*(ec+3*pc)*r0**2)
    U=[v0,y0,pi/4,rho*k*pc/3,rho*pc,0.]
    out=[]; X=X0
    if core:
        ev=lambda X,U:U[1]-p1*4*pi*exp(2*X); ev.terminal=True
        o=solve_ivp(rhs,(X,X+15),U,args=(s,x,True),events=lambda X,U,*a:ev(X,U),rtol=1e-11,atol=1e-16,method='DOP853') if False else None
        e=lambda X,U,*a:U[1]-p1*4*pi*exp(2*X)
        e.terminal=True; e.direction=-1
        o=solve_ivp(rhs,(X,X+20),U,args=(s,x,True),events=e,rtol=1e-10,atol=1e-18,method='DOP853'); X=o.t[-1];U=o.y[:,-1]
        q=sqrt(1-2*o.y[0]);n=(o.y[0]+o.y[1])/q;a=(1+o.y[1]-o.y[0])/q; T0=pi+arctan((a*a-1-2*a*n)/(n*q))
        if (o.y[2]>=T0).any(): return None
    e=lambda X,U,*a:U[1]
    e.terminal=True; e.direction=-1
    o=solve_ivp(rhs,(X,X+20),U,args=(s,x,False),events=e,rtol=1e-10,atol=1e-18,method='DOP853',max_step=.01)
    v,y,t,dv,dy,dt=o.y; q=sqrt(1-2*v); a=(1+y-v)/q; n=(v+y)/q; T0=pi+arctan((a*a-1-2*a*n)/(n*q))
    D=np.array([rhs(XX,UU,s,x,False)[:3] for XX,UU in zip(o.t,o.y.T)]).T
    gA=lambda dv,dy:(dy-dv)/q+a*dv/q**2; gN=lambda dv,dy:(dv+dy)/q+n*dv/q**2
    al,nl,ax,nx=gA(dv,dy),gN(dv,dy),gA(D[0],D[1]),gN(D[0],D[1])
    J=nl*ax-nx*al; tn=(dt*ax-D[2]*al)/J; H=n*n*tn+n*sin(2*t); inside=t<T0
    W1=D[0]*dy-D[1]*dv
    return dict(C=v[-1],F=t[-1]-T0[-1],H=H/n,ok=inside,x=o.t-X,W1=W1,v=v,y=y,P=2*y-n*n,core=core,n=n)
def scan(s,x,fs):
    """Least H1/(n delta) over the outer layer of core stars (delta: ln r beyond the corner, capped at 1), and the same just outside the corner."""
    p1=1/(1/x-1/s); out=[]
    for f in fs:
        r=star(p1*f,s,x)
        if r is None or not (r['ok']&(r['x']>1e-3)).any(): break
        i=r['ok']&(r['x']>1e-3); q=r['H'][i]/np.minimum(r['x'][i],1); out.append((f,r['C'],r['F'],q[0],q.min(),r['H'][i].min(),(r['W1'][i]>0).all()))
    return out
if __name__=='__main__':
    print('Core-envelope stars. H1/(n delta) just outside the corner and least anywhere, up to the surface or t=T0.')
    for s,x in ((1.,1/3),(1.,.34),(.8,1/3),(.6,1/3),(.5,1/3),(1.,.2),(1.,.45)):
        o=scan(s,x,np.geomspace(1.0005,60,40)); print('s %.2f x %.4f: stars %d, last pc/p1 %.2f, least at corner %.4f, least anywhere %.4f, W1>0 always %s'%(s,x,len(o),o[-1][0],min(a[3] for a in o),min(a[4] for a in o),all(a[6] for a in o)),flush=True)
    print('Linear stars pc<=p1 (covered by the computer proof for R72): s=1, x=1/3')
    print('  least H1/n %.4f'%min(r['H'][r['ok']&(r['x']>.5)].min() for r in (star(.5*f,1.,1/3) for f in np.linspace(.02,1,25))))
