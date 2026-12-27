"""Numerics for the sign (H) in terms that suit bounded arithmetic. State v,y,t,rho,W in x=ln r, with rho = 4 pi r^2 eps_surface and
W = 1/Om (W=0 at the corner). Also carries the derivatives in central pressure, to check H1>0 and equation (16) independently."""
import numpy as np, sys
from scipy.integrate import solve_ivp
def aux(v,y,t,z,s):
    q=np.sqrt(1-2*v);a=(1+y-v)/q;n=(v+y)/q;P=2*y-n*n;N=P+z-v;S,C=np.sin(t),np.cos(t)
    r=(1+2*y)*S*S+(1-2*n*n)*S*C+2*C*C
    rn=(4*C*C-4*n*n*S*C-2*a*a*S*S)/r; ra=n/a*((a*a+n*n)*S*S-(1-2*n*n)*S*C-2*C*C)/r
    b=2*y+n*n; T1=2*b*C*C+2*n*n*(1-b)*S*C-S*S*(a*a*b-4*a*a*n*n+2*n**4); T0=np.pi+np.arctan((a*a-1-2*a*n)/(n*q))
    return q,a,n,P,N,r,rn,ra,T1,T0
def f(X,U,s,x,core,var=True):
    v,y,t,rho,W,dv,dy,dt=U; k=1/x if core else 1/s; z=y/x if core else rho+y/s
    q,a,n,P,N,r,rn,ra,T1,T0=aux(v,y,t,z,s)
    def F(v,y,t,z):
        q=np.sqrt(1-2*v);a=(1+y-v)/q;n=(v+y)/q;g=n/q;N=2*y-n*n+z-v;S,C=np.sin(t),np.cos(t)
        return z-v,2*y-(y+z)*g,(((1+2*y)*S*S+(1-2*n*n)*S*C+2*C*C)/a-N/n*2*S*C)/q
    d=[w.imag/1e-20 for w in F(v+1e-20j*dv,y+1e-20j*dy,t+1e-20j*dt,z+1e-20j*k*dy)]
    w=y+z; zp=2*z-w*n/q*k
    Wd=0 if core else (P/n-W*(3*q-n*k-2*a+4*n+N/n-2*q*zp/(z-v))-W*W*k*n*(n*q+w)/(z-v))/q
    return [*F(v,y,t,z),2*rho,Wd,*d]
def cand(s,x,c0):
    """c0 = ln of core radius in units where eps_c scale: start with rho_eps small, run core until e-folds, return corner state; here c0 is y/x at start of outer layer via event"""
def core(s,x):
    z0=1e-7; th=x; U=[z0/3*(1-0*z0),th*z0,np.pi/4,0,0,0,0,0]
    # derivatives along a scale-free core are proportional to the x-derivatives; set them at the corner
    e=lambda X,U,*A:U[2]-aux(U[0],U[1],U[2],U[1]/x,s)[-1]
    e.terminal=True; return solve_ivp(f,(np.log(z0)/2,20),U,args=(s,x,True),events=e,rtol=1e-11,atol=1e-16,method='DOP853',dense_output=True)
def outer(s,x,U0):
    v,y,t=U0[:3]; rho=y/x-y/s; D=f(0,[v,y,t,rho,0,0,0,0],s,x,True)[:3]
    e=lambda X,U,*A:U[1]
    e.terminal=True
    e2=lambda X,U,*A:U[2]-aux(U[0],U[1],U[2],U[3]+U[1]/s,s)[-1]
    e2.terminal=True;e2.direction=1
    return solve_ivp(f,(0,20),[v,y,t,rho,0,*D],args=(s,x,False),events=(e,e2),rtol=1e-10,atol=1e-16,method='DOP853',max_step=.02)
if __name__=='__main__':
    s=1.
    for x in(1/3,.34,.2,.45):
        c=core(s,x); print('x',x,'core ends at X',c.t[-1],'state',c.y[:3,-1])
        for X in list(np.linspace(-6,c.t[-1]-1e-3,14)):
            o=outer(s,x,c.sol(X)); v,y,t,rho,W,dv,dy,dt=o.y; z=rho+y/s; q,a,n,P,N,r,rn,ra,T1,T0=aux(v,y,t,z,s)
            k=1/s;w=y+z;g=n/q; vp=z-v;yp=2*y-w*g; W1=vp*dy-yp*dv; M1=vp*k*dy-(2*z-w*g*k)*dv; i=o.t>.02
            Om=-q*n*M1/W1/vp; tp=np.array([f(0,U,s,x,False)[2] for U in o.y.T]); ap=P/q; da=(dy+g*dv)/q
            num=n*(dt*ap-tp*da)-np.sin(2*t)*W1/q**2; H1=-num*n*q*q/W1; h=H1*a*vp/(n*n*r); cc=(1-h)*n/P
            pos=P>0
            print('X %.3f C %.4f F %+.3f rho_end %.3f | min T1/(b+n2) (P>0) %.3f min all %.3f | min 1+W(rn+ra) %.3f | min c %.3f min h/min(dx,1) %.3f | W err %.1e | max W %.3g, min P/n %.2f min(z-v)/v %.3f'%(X,v[-1],t[-1]-T0[-1],rho[-1],(T1/(2*y+2*n*n))[pos].min(),(T1/(2*y+2*n*n)).min(),(1+W*(rn+ra)).min(),cc[i].min(),(h[i]/np.minimum(o.t[i],1)).min(),abs(W*Om-1)[i].max(),W.max(),(P/n).min(),(vp/v).min()))
