"""Vacuum 5D bubble evolution, SO(3)xU(1). ds2=e^{2a}(-dt2+dx2)+x^2e^{2b}dchi2+e^{2s}dOmega (chi period 2pi).
Written by the judge from R_ab=0, independent of bubble_kick.py."""
import numpy as np
from scipy.integrate import solve_ivp
def deriv(u,h):
    # even in x, grid x=(i+1/2)h, 4th order
    e=np.concatenate([u[1::-1],u,[3*u[-1]-3*u[-2]+u[-3]]]);e=np.append(e,3*e[-1]-3*e[-2]+e[-3])
    d1=(e[:-4]-8*e[1:-3]+8*e[3:-1]-e[4:])/(12*h)
    d2=(-e[:-4]+16*e[1:-3]-30*e[2:-2]+16*e[3:-1]-e[4:])/(12*h*h)
    return d1,d2
def ko(u,h,eps):
    e=np.concatenate([u[2::-1],u,[u[-1]]*3])
    return eps/64/h*(e[:-6]-6*e[1:-5]+15*e[2:-4]-20*e[3:-3]+15*e[4:-2]-6*e[5:-1]+e[6:])
def rhs(y,x,h,eps):
    a,b,s,at,bt,st=y
    ax,axx=deriv(a,h);bx,bxx=deriv(b,h);sx,sxx=deriv(s,h)
    Q=sx*(1/x+bx)-st*bt;S=sx**2-st**2;c=np.exp(2*a-2*s)
    att=axx-(2*Q+S-c); btt=bxx+2*Q+bx**2-bt**2+2*bx/x; stt=sxx-(c-Q-2*S)
    return np.array([at,bt,st,att+ko(at,h,eps),btt+ko(bt,h,eps),stt+ko(st,h,eps)])
def con(y,x,h):
    # R_tx=0: f_tx/f - (a_x f_t + a_t f_x)/f + 2[r_tx/r -(a_x r_t+a_t r_x)/r]=0
    a,b,s,at,bt,st=y
    ax,_=deriv(a,h);bx,_=deriv(b,h);sx,_=deriv(s,h);btx,_=deriv(bt,h);stx,_=deriv(st,h)
    fx=1/x+bx
    return btx+bt*fx-ax*bt-at*fx+2*(stx+st*sx-ax*st-at*sx)
def ham(y,x,h):
    # G_tt=0 -> f''/f+2r''/r+r'^2/r^2+2f'r'/(fr) - ax(fx+2sx) - at(bt+2st) - st^2 -2 bt st - e^{2a-2s}=0
    a,b,s,at,bt,st=y
    ax,_=deriv(a,h);bx,bxx=deriv(b,h);sx,sxx=deriv(s,h);fx=1/x+bx
    return bxx+bx**2+2*bx/x+2*(sxx+sx**2)+sx**2+2*fx*sx-ax*(fx+2*sx)-at*(bt+2*st)-st**2-2*bt*st-np.exp(2*a-2*s)
def data(rpp,x,Lbr):
    """solve constraint for f given r''(l); returns r,f on grid; Lbr=breakpoints"""
    y0=[1.,0.,0.,1.];l0=0.;R=np.zeros_like(x);F=np.zeros_like(x)
    pts=sorted(set([0.]+[p for p in Lbr if 0<p<x[-1]]+[x[-1]]))
    for p,q in zip(pts[:-1],pts[1:]):
        def g(l,y):
            r,p_,f,g_=y;k=rpp(l);return [p_,k,g_,-(2*p_/r*g_+(2*k/r-(1-p_*p_)/r**2)*f)]
        m=(x>p)&(x<=q)
        so=solve_ivp(g,[p,q],y0,method='DOP853',rtol=1e-12,atol=1e-14,max_step=(q-p)/40,dense_output=True)
        
        if m.any(): z=so.sol(x[m]);R[m]=z[0];F[m]=z[2]
        y0=list(so.y[:,-1])
    r,p,f,g_=y0;mu=r*(1-p*p)/2;fr=g_/p;E=2*mu-fr*r*r/(f+fr*r)
    return R,F,E
def run(R,F,x,tmax,cfl=.25,eps=.3,rec=20,verbose=False):
    h=x[1]-x[0];y=np.array([0*x,np.log(F/x),np.log(R),0*x,0*x,0*x]);t=0;tau=0;out=[];n=0
    ax0=lambda u:(9*u[0]-u[1])/8
    L=x[-1]
    while t<tmax:
        if n%rec==0:
            # areal data; only trust inside domain of dependence x<L-t
            k=max(10,int((L-t)/h)-20);a,b,s,at,bt,st=y
            sx=deriv(s,h)[0];bx=deriv(b,h)[0]
            thp=2*st+bt+(2*sx+1/x+bx);thm=2*st+bt-(2*sx+1/x+bx)
            j=slice(0,k)
            out.append((t,tau,np.exp(ax0(s)),np.exp(s[j]).min(),bool((thp[j]<0).any()),np.abs(con(y,x,h)[4:k]).max(),np.abs(ham(y,x,h)[4:k]).max(),ax0(a)-ax0(b)))
        dt=cfl*h
        with np.errstate(all='ignore'):
            k1=rhs(y,x,h,eps);k2=rhs(y+dt/2*k1,x,h,eps);k3=rhs(y+dt/2*k2,x,h,eps);k4=rhs(y+dt*k3,x,h,eps)
        yn=y+dt/6*(k1+2*k2+2*k3+k4)
        if not np.isfinite(yn).all(): out.append(('blowup',t));break
        tau+=dt*np.exp(ax0(y[0]));y=yn;t+=dt;n+=1
    return out,y
