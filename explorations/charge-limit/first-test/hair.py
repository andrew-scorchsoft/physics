# scale-invariant hairy point-charge solutions. unknown (B0,h0) at given f0,q,Delta; A0=1
import numpy as np, sys, time
from scipy.integrate import solve_ivp
from scipy.optimize import root
from rhs import rhs,con
def shoot(b0,h0,f0,q,D,Y):
    m2=D*(D-3); y0=1e-3
    ra=8*f0**2*h0**2*q**2-4*f0**2*m2+2*h0**2/b0+6-2/b0
    rb=-4*f0**2*b0*m2+2*h0**2+6*b0-2
    rh=2*f0**2*h0*q**2; rf=-f0*h0**2*q**2+f0*m2
    v=[1+ra*y0**2/4,b0+rb*y0**2/4,y0**2,h0+rh*y0**2/4,f0+rf*y0**2/4,ra*y0/2,rb*y0/2,2*y0,rh*y0/2,rf*y0/2]
    def F(y,v): return list(v[5:])+list(rhs(*v,q,m2))
    ev=lambda y,v:min(v[0],v[1],v[2]-1e-9,50-abs(v[4])); ev.terminal=True
    s=solve_ivp(F,(y0,Y),v,method='DOP853',rtol=1e-10,atol=1e-12,events=ev)
    if s.t[-1]<Y-1e-9: return None
    return s.y[:,-1],s
def res(p,f0,q,D,Y):
    r=shoot(p[0],p[1],f0,q,D,Y)
    if r is None: return np.array([1e2,1e2])
    a,b,e,h,f,a1,b1,e1,h1,f1=r[0]
    return np.array([(e-b+1)/b, (f1+D*f)/(f0 if f0 else 1)*np.exp(-(D-3)*Y)])
def aval(p,f0,q,D,Y):
    a,b,e,h,f,a1,b1,e1,h1,f1=shoot(p[0],p[1],f0,q,D,Y)[0]
    # h -> a/.. : boundary value with 1/y tail: h = h_inf - c e^{-y}; h1 = c e^{-y}
    return (h+h1)*np.sqrt(b/a)
if __name__=='__main__':
    D=float(sys.argv[1]); qr=float(sys.argv[2]); q=qr*D; Y=float(sys.argv[3])
    # check EM: f0=0,rho0
    r0=.6; Q=np.sqrt(r0**2*(1+2*r0-3*r0**2)); 
    # in EM F over AdS2 constant: h const =Q (A=B)
    p=[r0**2,Q/r0]  # A0=1 => h0 = Q*sqrt(A0/B0)
    print('EM check',res(p,0.,q,D,Y),aval(p,0.,q,D,Y),Q)
    # start of branch: lam(rho0)=q^2 Q^2 
    from pc import lam
    from scipy.optimize import brentq
    g=lambda r:(lambda t:t[1]-q*q*t[0])(lam(r,D,50))
    rs=np.linspace(.36,.99,60); gs=[g(r) for r in rs]; st=[brentq(g,rs[i],rs[i+1]) for i in range(59) if gs[i]*gs[i+1]<0]
    for r in st:
        Q=np.sqrt(r**2*(1+2*r-3*r**2)); print('bifurcation rho0',r,'a',Q)
    r=st[-1]; Q=np.sqrt(r**2*(1+2*r-3*r**2)); p=np.array([r**2,Q/r]); pold=p; f0=0.; df=.02; out=[]; t0=time.time()
    while time.time()-t0<45 and df>1e-4:
        f=f0+df; guess=p+(p-pold)*(df/dfold if out else 0)
        s=root(res,guess,args=(f,q,D,Y),tol=1e-10)
        if np.abs(s.fun).max()<1e-6:
            pold=p;p=s.x;f0=f;dfold=df;a=aval(p,f,q,D,Y); out.append((f,p[0],p[1],a)); 
            if len(out)%3==1: print('f0 %.3f B0 %.4f h0 %.4f a %.5f'%out[-1],flush=True)
            df=min(df*1.2,.05)
        else: df/=2
    print('last f0 %.3f B0 %.4f h0 %.4f a %.5f'%out[-1] if out else 'none')
