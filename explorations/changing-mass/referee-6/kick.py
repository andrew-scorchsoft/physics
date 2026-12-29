"""What kappa does. Uniform kick at t=0 (J=delta(t), same everywhere): the true field is sin(mt)/m.
The averaged rule gives g(t)=2 pi int_0^{t^2} sqrt(t^2-s) <K_m>(s) ds. Exact Poisson average below v=3000,
leading fluctuation term (v/2)F'' above. Compare g with and without the factor (1-kappa) on the link term."""
import numpy as np
from scipy.special import j1,jv,gammaln
from scipy.interpolate import CubicSpline
from kappa import kap,direct0
c=np.sqrt(24/np.pi); k=np.pi/24                    # rho=1: tau^2=c sqrt n
def F(x2,m): x=np.sqrt(x2); return -(m*m/4/np.pi)*np.where(x>1e-8,j1(x)/np.where(x>1e-8,x,1),.5)
def err(tau,m):                                     # <tail> minus true tail
    v=k*tau**4; a=m*m*c; out=np.zeros_like(tau)
    lo=v<3000
    n=np.arange(0,3800); Fn=F(a*np.sqrt(n),m)
    vl=np.maximum(v[lo],1e-300)
    ol=np.zeros(lo.sum())
    for i in range(0,lo.sum(),500):
        q=vl[i:i+500,None]; ol[i:i+500]=(np.exp(n*np.log(q)-q-gammaln(n+1))*Fn).sum(1)-F(a*np.sqrt(q[:,0]),m)
    out[lo]=ol; x=m*tau[~lo]; pre=-(m*m/4/np.pi)
    out[~lo]=pre*(a*a/8*jv(3,x)/x**3/4+a/(8*np.sqrt(v[~lo]))*jv(2,x)/x**2/2)
    return out
if __name__=='__main__':
    print('error of the kicked field times m (true amplitude is 1)')
    for ml in(.1,.3,1.):
        m=ml; K=direct0(ml)[0]; Kf=float(kap(ml))
        tm=np.array([1,3,10,30,100,300.,1000.]); ts=tm/m
        g=np.concatenate([np.linspace(0,12,6001),np.geomspace(12,ts[-1]*1.0001,20000)[1:]]); E=CubicSpline(g,err(g,m))
        print(f'm l={ml}: kappa={K:+.7f} (closed form {Kf:+.7f})')
        for t in ts:
            th=(np.arange(400000)+.5)/400000*np.pi/2; tau=t*np.sin(th); w=2*tau*t*t*np.cos(th)**2*np.pi/2/400000*2*np.pi
            # resolve small tau too: split at tau=12
            def I(f):
                if t<=12: return (f(tau)*w).sum()
                y=np.linspace(0,12,24001); s=2*np.pi*f(y)*2*y*np.sqrt(t*t-y*y); A=np.trapezoid(s,y)
                t0=np.arcsin(12/t); th=t0+(np.arange(400000)+.5)/400000*(np.pi/2-t0); z=t*np.sin(th)
                return A+(2*np.pi*f(z)*2*z*t*t*np.cos(th)**2).sum()*(np.pi/2-t0)/400000
            link=I(lambda y:np.exp(-k*y**4)/(2*np.pi*np.sqrt(6)))
            tail=I(E); e0=(link-t)+tail
            print(f'   mt={m*t:6.0f}  as published {m*e0:+.6f}   kappa*mt {K*m*t:+.6f}   link term x(1-kappa) {m*(e0-K*link):+.6f}   with closed form {m*(e0-Kf*link):+.6f}')
