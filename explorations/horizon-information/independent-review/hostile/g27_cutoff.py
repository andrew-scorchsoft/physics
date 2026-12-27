"""Gravity 27, Theorem compact: what happens to the near-optimal compact pulse just after the cutoff.
Linear (small-amplitude) limit on Schwarzschild, r_h=1, x=1/r, U=r^2 phi_r (= tau/x):
  U_v = c x^2 U_x + (x^2 c_x + x c) U - theta,  theta_x = c U,  theta(x=0)=I'(v),  c=(1-x)/2.
Marginal mass gained ~ (1/2) int theta(x=1)^2 dv, incident energy (1/2) int I'^2 dv.
"""
import sys, numpy as np
from scipy.optimize import brentq
k=brentq(lambda z:np.tan(z)-z,4.4,4.6)
def run(d,shape,shut,after,n):
    s=np.linspace(0,1,n+1); x=s**2; c=(1-x)/2; dx=np.diff(x)
    xc=x*x*(-.5)+x*c; sp=c*x*x
    ramp=lambda z:np.clip(z,0,1)**3*(10-15*np.clip(z,0,1)+6*np.clip(z,0,1)**2)
    g=(lambda t:np.cos(k*(1-t))-np.cos(k)) if shape=='k' else (lambda t:np.sin(2*np.pi*t))
    gp=(lambda t:k*np.sin(k*(1-t))) if shape=='k' else (lambda t:2*np.pi*np.cos(2*np.pi*t))
    cut=lambda v:ramp(v/min(1.,d/50))*ramp((d-v)/shut)
    tv=np.concatenate([np.linspace(0,d-2*shut,400001),np.linspace(d-2*shut,d,20001)[1:]])
    raw=lambda v:(g(v/d)/2+gp(v/d)/d)*cut(v)*(v<=d)
    # fixed bump restores int I' dv = 0 exactly
    bump=lambda v:np.where((v>0)&(v<d),np.sin(np.pi*np.clip(v/d,0,1))**4,0.)
    A=np.trapezoid(raw(tv),tv)/np.trapezoid(bump(tv),tv)
    P=lambda v:raw(v)-A*bump(v)
    I=np.trapezoid(P(tv)**2,tv)/2
    def rhs(U,v):
        th=P(v)+np.concatenate([[0],np.cumsum(.5*(c[1:]*U[1:]+c[:-1]*U[:-1])*dx)])
        Ux=np.zeros_like(U); Ux[:-1]=np.diff(U)/dx
        # second-order one-sided (towards larger x = where rays come from)
        a=dx[:-1];b=dx[1:]
        Ux[:-2]=-U[:-2]*(2*a+b)/(a*(a+b))+U[1:-1]*(a+b)/(a*b)-U[2:]*a/(b*(a+b))
        return sp*Ux+xc*U-th, th[-1]
    U=np.zeros(n+1); v=0.; M=0.; out={}
    base=min(2./n,.02)*2
    marks=[d]+[d+a for a in after]
    for m in marks:
        while v<m-1e-12:
            h=base
            if v<d<=m:
                if v>=d-shut-1e-9: h=min(h,shut/20)
                else: h=min(h,d-shut-v)
            elif v<d+0.: pass
            h=min(h,m-v)
            k1,t1=rhs(U,v);k2,t2=rhs(U+h/2*k1,v+h/2);k3,t3=rhs(U+h/2*k2,v+h/2);k4,t4=rhs(U+h*k3,v+h)
            M+=h*(t1**2+2*t2**2+2*t3**2+t4**2)/12
            U=U+h/6*(k1+2*k2+2*k3+k4); v+=h
        out[m-d]=M/I
    return out
if __name__=="__main__":
    show=lambda d,o:{float(a):round(float(r)*d*d,1) for a,r in ((round(a,2),r) for a,r in o.items())}
    print("d^2 M(T+Delta)/I, keyed by Delta (units r_h)")
    for n,ds in ((128,(100,300,1000)),(256,(300,))):
        for d in ds:
            print(n,"4k^2 profile,  shut-off time .1/d, d=%d"%d,show(d,run(d,'k',.1/d,[1,2,5,30],n)),flush=True)
            print(n,"4k^2 profile,  shut-off time 1,    d=%d"%d,show(d,run(d,'k',1.,[5],n)),flush=True)
            print(n,"sin(2 pi t),   shut-off time 1,    d=%d"%d,show(d,run(d,'s',1.,[5,30],n)),flush=True)
    print("4k^2=",4*k*k," 16pi^2=",16*np.pi**2)
