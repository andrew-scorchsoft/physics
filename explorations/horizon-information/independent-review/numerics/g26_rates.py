"""G26: F_* from the ray+mass equations in advanced time (backward shooting from P=0,R=R_N),
record from cosmic-time quadrature a=sinh(3t/2)^(2/3); 1/10 coefficient; adversarial m_v."""
import numpy as np
from mpmath import mp, mpf, quad, sinh, coth, asinh, sqrt, odefun, taylor, inf, findroot
from scipy.integrate import solve_ivp, quad as q_
from scipy.optimize import brentq, minimize
NS=6000; mp.dps=30; L=3; RN=1/np.sqrt(3)
def record(yb,y0=8):
    a=lambda t:sinh(1.5*t)**(mpf(2)/3); H=lambda t:coth(1.5*t); T=lambda y:asinh(mpf(y)**-1.5)/1.5
    R=lambda t:a(t)*quad(lambda s:1/a(s),[t,t+1,t+3,t+8,t+20,t+60])
    t0,tb=T(y0),T(yb); r=R(tb); p=(H(tb)*r-1)/a(tb)
    mp.dps=20; J=quad(lambda t:(1-L*R(t)**2)*a(t),[t0,(t0+tb)/2,tb]); mp.dps=30
    Hd=-1.5/sinh(1.5*tb)**2; Rpp=r*Hd/a(tb)**2
    return r,p,J,-J**2*Rpp/(4*r)
def Pb(F,Rb,rtol=1e-12):
    # backward in v from the marginal end (P=0,R=R_N): s=-v
    f=lambda s,z:[-z[1]/(2*z[0]),-(1-L*z[0]**2)*z[1]/(2*z[0])+2*F]
    e=lambda s,z:z[0]-Rb
    e.terminal=True; s=solve_ivp(f,(0,1e4),[RN,0.],events=e,rtol=rtol,atol=1e-15,method='DOP853'); return s.y[1,-1]
if __name__=='__main__':
    pap={4:(.00723881,.01293151,.01271456,.01136409),3:(.02130297,.00702287,.02211749,.02208531),2.8:(.32901623,.00522509,.32905070,.32905064),2.791:(3.74610659,.00514232,3.74610955,3.74610955)}
    rec={}
    for yb in pap:
        r,p,J,Fb=record(yb); xb=1-L*r**2; A=sqrt(3)*J*p; Lb=A**2/(4*xb); r,P=float(r),float(J*p); rec[yb]=(r,P,float(Fb))
        Fs=brentq(lambda F:Pb(F,r)-P,float(Lb)*.9,float(Lb)*3+.1,xtol=1e-14,rtol=1e-13)
        d=float(xb)**1.5/5/np.sqrt(1-float(xb)); up=((d+np.sqrt(d*d+4*float(Lb)))/2)**2
        print('y_b=%g'%yb,'mine L_b %.8f F_b %.8f F* %.8f 2term %.8f'%(Lb,Fb,Fs,Lb+A*xb/10),'paper',pap[yb],'bracket ok',float(Lb)<Fs<=up,'coef %.6f'%((Fs-float(Lb))/float(A*xb)))
        rec[yb]+= (Fs,)
    print('second coefficient, high precision Taylor in advanced time: (F*-L_b)/(A x_b)')
    from mpmath import mpf as m
    for yb in (2.795,2.791,2.7902):
        r,p,J,_=record(yb); xb=1-3*r**2; A=sqrt(3)*J*p; P=J*p; Lb=A**2/(4*xb)
        def end(F):
            z=[1/sqrt(m(3)),m(0)]; # RK of high order via Taylor-odefun is slow; use Richardson-extrapolated midpoint in R^2 time
            f=lambda z:(-z[1]/(2*z[0]),-(1-3*z[0]**2)*z[1]/(2*z[0])+2*F)
            # change variable: integrate in P (monotone), P from 0 to its target; R(P)
            g=lambda PP,R:(-PP/(2*R))/(2*F-(1-3*R*R)*PP/(2*R))
            def rk(n):
                h=P/n; R=1/sqrt(m(3)); 
                for i in range(n):
                    q=i*h; a=g(q,R); b=g(q+h/2,R+h/2*a); c=g(q+h/2,R+h/2*b); d=g(q+h,R+h*c); R+=h/6*(a+2*b+2*c+d)
                return R
            a,b=rk(40),rk(80); return b+(b-a)/15-r
        F=findroot(end,(Lb,Lb+A*xb/5)); print('  y_b=%g x_b=%.3e coef %s'%(yb,xb,mp.nstr((F-Lb)/(A*xb),10)))
    print('adversarial rate histories: least peak that still stops the ray below R_N')
    rng=np.random.default_rng(0)
    for yb in (4,3,2.8):
        r,P,Fb,Fs=rec[yb]; V=P/Fs     # time scale
        def stops(F,s,vs):
            z=np.array([r,P]); n=NS; h=6*V/n
            k=np.interp(np.arange(2*n+1)/2*h,vs,s)*F
            f=lambda z,mv:np.array([z[1]/(2*z[0]),(1-L*z[0]**2)*z[1]/(2*z[0])-2*mv])
            for i in range(n):
                a=f(z,k[2*i]);b=f(z+h/2*a,k[2*i+1]);c=f(z+h/2*b,k[2*i+1]);d=f(z+h*c,k[2*i+2]); z=z+h/6*(a+2*b+2*c+d)
                if z[1]<=0: return True
                if z[0]>=RN: return False
            return False
        def least(s):
            s=np.clip(s,0,1); s=s/s.max(); vs=np.linspace(0,2*V,len(s))
            lo,hi=.5*Fs,50*Fs
            if not stops(hi,s,vs): return 1e3
            for _ in range(18):
                mid=np.sqrt(lo*hi); lo,hi=(lo,mid) if stops(mid,s,vs) else (mid,hi)
            return hi/Fs
        rnd=[least(rng.random(8)**rng.choice([.1,.5,1,2])) for _ in range(4)]
        o=minimize(least,rng.random(5)*.5+.5,method='Nelder-Mead',options=dict(maxfev=30,xatol=1e-3))
        print('  y_b=%g random min F/F*=%.5f, optimised %.6f, constant history %.6f'%(yb,min(rnd),o.fun,least(np.ones(5))),flush=True)
