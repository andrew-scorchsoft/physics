import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def f_end(q,rp,D):
    m2=D*(D-3);Q=rp*np.sqrt(1+3*rp**2);L2=rp**2/(1+6*rp**2);e=Q/rp**2
    k=m2*L2-q*q*e*e*L2*L2
    if k<-.25:return -1.
    al=-.5+np.sqrt(.25+k)
    # psi=(x/(x+r+... ))^al * ... use phi, x=r-rp, log variable u=ln x ; y=phi/x^al
    def zero(u,y):return y[0]
    zero.terminal=True
    def rhs(u,y):
        x=np.exp(u);r=x+rp;h=(r*r+2*rp*r+3*rp*rp+1)/r**2;hp=(2*r+2*rp)/r**2-2*h/r
        # f=x^2 h ; (r^2 f phi')'/r^2 + (q^2A^2/f - m2) phi=0 ; w=dphi/du
        A=Q*x/(rp*r)
        ph,w=y
        # f phi'' + (f'+2f/r)phi'... ; phi'=w/x, phi''=(w_u-w)/x^2
        fpr=2*x*h+x*x*hp
        return [w-al*ph, w-(x*x/(x*x*h))*((fpr+2*x*x*h/r)*w/x+(q*q*A*A/(x*x*h)-m2)*ph)-al*w]
    u0=np.log(1e-6*rp);u1=np.log(40.)
    s=solve_ivp(rhs,[u0,u1],[1,al],method='LSODA',rtol=1e-10,atol=1e-13,events=zero)
    ph,w=s.y[:,-1]
    if len(s.t_events[0]) or s.y[0].min()<0:return -1.
    # want decay r^-D : growing part coefficient ~ w+D ph
    return (w+D*ph)/abs(ph)
def qth(rp,D):
    qs=np.linspace(.4*D,2.2*D,80);p=f_end(qs[0],rp,D)
    for a,b in zip(qs[:-1],qs[1:]):
        n=f_end(b,rp,D)
        if n<0:
            for _ in range(40):
                c=(a+b)/2
                if f_end(c,rp,D)>0:a=c
                else:b=c
            return a
    return np.nan
if __name__=="__main__":
    for D in [2,4,5,6,7,8,10]:
        print(D,' '.join('%g:%.5f'%(rp,qth(rp,D)/D) for rp in [.01,.03,.05,.1,.15,.2,.3,.5,1.,3.]),flush=True)
