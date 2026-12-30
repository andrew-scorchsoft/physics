# Direct PDE: (box-m^2)phi=0 in GLOBAL static conformal AdS5 coords (T,chi), S^3-symmetric, inside a moving mirror
# cos chi_w = cosT/cosh(rho_w) (= the SO(4,1) wall).  No dS separation is used.
import numpy as np, sys
from scipy.optimize import brentq
from s1_thresholds import lam_ball, ball
def run(m2,rw,eta_end,N=3000,seed=0,mode='bump'):
    cr=np.cosh(rw)
    u=(np.arange(N)+0.5)/N; du=1/N      # phi,pi at cell centres; wall at u=1
    def geom(T):
        X=np.arccos(np.cos(T)/cr); return X, np.sin(T)/(cr*np.sin(X))
    def rhs(T,p,q):
        X,V=geom(T); chi=u*X
        P=np.concatenate(([p[1],p[0]],p,[-p[-1],-p[-2]]))  # even at 0, odd at wall (phi=0)
        # 2nd-order one-sided phi_u at wall for pi boundary value
        pw=-(3*p[-1]-p[-2]/3)/du
        qw=-V*pw/X
        Q=np.concatenate(([q[1],q[0]],q,[2*qw-q[-1],2*qw-q[-2]]))
        pu=(P[3:-1]-P[1:-3])/(2*du); puu=(P[3:-1]-2*P[2:-2]+P[1:-3])/du**2; qu=(Q[3:-1]-Q[1:-3])/(2*du)
        dp=q+u*V/X*pu
        dq=u*V/X*qu+puu/X**2+3/(np.sin(chi)*np.cos(chi))*pu/X-m2/np.cos(chi)**2*p
        return dp,dq,pw
    Xf=lambda T: np.arccos(np.cos(T)/cr)
    if mode=='bump':   # generic: compact support well inside, zero velocity
        chi=u*Xf(0); r=np.arctanh(np.sin(chi)); c0=0.45*rw; w=0.35*rw
        s=(r-c0)/w; p=np.where(abs(s)<1,np.exp(-1/np.maximum(1-s**2,1e-12)),0.)
    q=0*p; T=0.; out=[]
    Tend=np.arctan(np.tanh(rw)*np.sinh(eta_end))   # tan T = tanh(rw) sinh(eta)
    while T<Tend-1e-13:
        X,V=geom(T); dt=min(0.5*du*X, Tend-T, 0.02*(np.pi/2-T))
        k1=rhs(T,p,q); k2=rhs(T+dt/2,p+dt/2*k1[0],q+dt/2*k1[1]); k3=rhs(T+dt/2,p+dt/2*k2[0],q+dt/2*k2[1]); k4=rhs(T+dt,p+dt*k3[0],q+dt*k3[1])
        X,V=geom(T); flux=np.cos(X)*abs(k1[2]/X)*np.sqrt(max(1-V**2,0)); eta=np.arcsinh(np.tan(T)/np.tanh(rw))
        out.append((eta,flux*np.sign(k1[2])))
        p=p+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); q=q+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); T+=dt
    return np.array(out)
def lam_exact(m2,rw):
    C=lam_ball(rw,np.sqrt(-4-m2),8000)     # (lam+1)(lam+2)=C ; M2=2-C
    d=0.25+C
    return (-1.5+np.sqrt(d)) if d>=0 else None
def slope(o,a,b,lam=None):
    k=(o[:,0]>a)&(o[:,0]<b); e=o[k,0]; f=np.log(abs(o[k,1])); return np.polyfit(e,f,1)[0]
if __name__=='__main__':
    print('GROWTH RATE: d ln|n.grad phi|/d(Ht) from PDE  vs lambda from separated eigenproblem')
    for m2,rw,ee in [(-7.20,3.5,2.6),(-7.20,4.0,2.2),(-6.25,4.0,2.6)]:
        for N in (1500,3000):
            o=run(m2,rw,ee,N); L=lam_exact(m2,rw)
            # finite-eta correction: closed-slicing homogeneous mode obeys Y''+3 tanh Y'=lam(lam+3)Y; slope -> lam
            print(f'  m2={m2} rho_w={rw} N={N}: PDE slope (last 0.6) {slope(o,ee-0.6,ee):.4f}   separated lambda {L:.4f}  Gamma*L={L/np.sinh(rw):.4f}',flush=True)
    print('THRESHOLD: m2=-7.20, rho*=%.4f'%ball(np.sqrt(3.2)))
    for rw in (2.0,2.2,2.5,2.7):
        o=run(-7.20,rw,4.0,2000); L=lam_exact(-7.20,rw)
        env=lambda a,b: abs(o[(o[:,0]>a)&(o[:,0]<b),1]).max()
        print(f'  rho_w={rw}: max|flux| on eta in (1,2),(2,3),(3,4): {env(1,2):.3e} {env(2,3):.3e} {env(3,4):.3e}  slope(3.4,4)={slope(o,3.4,4):.3f} separated lambda={L}',flush=True)
