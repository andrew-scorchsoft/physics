"""Explicit smooth homogeneously stable states approaching
   delta=2n vB^2 -> d exp(-2a/(1-a)), a=(n-1)xi/d, xi=mu rho/(Ts).
Coordinate l=log b (origin arbitrary). Data u(l)>0,w(l)>0 analytic; everything else by quadrature.
 c=C/C_h=1+xi(1+z)^-p, z=e^{(n-1)l}  (K=1/Z>0 finite at b=0)
 u = d*e^{2Dl'}/(1+e^{2Dl'}) * [tail+(1-tail)/(1+e^{(l-l2)/wd})],  l'=l-l0
Stability: Riccati N (need N<=0 at end, no blow up) and LDL sign counts of P1 form on several grids."""
import numpy as np, sys
from scipy.integrate import solve_ivp
from adversary import signcount
def state(n,xi,eps,l2,p=4,Dl=None,l0=0.,wd=.25,tail=1e-4,um=1.):
    d=n+1;k=n-1;Dl=Dl or (d/2+.5)
    c=lambda l:1+xi*np.exp(-p*np.logaddexp(0,k*l))
    def w(l):
        return k*p*xi*np.exp(k*l-(p+1)*np.logaddexp(0,k*l))/c(l)
    def wl(l):
        W=w(l);return W*(k-k*(p+1)/(1+np.exp(-k*l))+W)
    a=2*Dl
    def u(l):
        s=1/(1+np.exp(-a*(l-l0)));t=1/(1+np.exp(np.clip((l-l2)/wd,-700,700)));return um*d*s*(tail+(1-tail)*t)
    def ul(l):
        s=1/(1+np.exp(-a*(l-l0)));t=1/(1+np.exp(np.clip((l-l2)/wd,-700,700)))
        return um*d*(a*s*(1-s)*(tail+(1-tail)*t)-s*(1-tail)*t*(1-t)/wd)
    Sig=lambda l:c(l)*(k+u(l)+w(l))
    Sigl=lambda l:c(l)*(-w(l)*(k+u(l)+w(l))+ul(l)+wl(l))
    lm=-12.
    # y=(log J, tau)  J=R/f ; R=C b^d/q small at lm: R=eps*c*e^{d l}, x=R/d approx
    R0=eps*(1+xi)*np.exp(d*lm)
    # y: logJ, tau, N, log q
    def rhs(l,y):
        J=np.exp(y[0]);g=u(l)+w(l)
        return [d-g+J,J,Sigl(l)+J*y[2]**2/(2*u(l)*c(l)),u(l)]
    ev=lambda l,y:y[1]-22; ev.terminal=True
    bl=lambda l,y:y[2]-1e4; bl.terminal=True
    try:s=solve_ivp(rhs,[lm,l2+400],[np.log(R0),R0/d,0,0],method='LSODA',rtol=1e-10,atol=1e-13,events=[ev,bl],max_step=.2,dense_output=True)
    except ValueError:return dict(ok=False)   # Riccati blow-up inside one step
    ok=s.success and len(s.t_events[0])>0
    out=dict(ok=ok,s=s,u=u,w=w,c=c,Sig=Sig,n=n)
    if ok:
        out['delta']=np.exp(s.y[0,-1]-s.y[1,-1]);out['N']=s.y[2];out['stable']=s.y[2,-1]<=1e-9 and s.y[2].max()<1e3
        out['logq']=s.y[3,-1];out['lh']=s.t[-1]
        out['xi']=np.log(c(-60)/1)  # log H
    return out
def count(S,N):
    s=S['s'];l=np.interp(np.linspace(0,1,N+1),np.linspace(0,1,len(s.t)),s.t)   # follow the adaptive steps
    m=(l[1:]+l[:-1])/2;h=np.diff(l);J=np.exp(s.sol(m)[0])
    A=S['Sig'](m);kp=2*S['u'](m)*S['c'](m)/J/h
    H=S['Sig'](np.array([-60.]))[0]
    return signcount(np.r_[H-A[0],A[:-1]-A[1:],A[-1]-S['Sig'](l[-1:])[0]],kp)
def best(n,xi,eps,**kw):
    a=(n-1)*xi/(n+1);x1=1-np.exp(-2*a/(1-a))
    lo,hi=0.5,0.6
    while state(n,xi,eps,hi,**kw).get('stable'):
        lo=hi;hi=hi*1.3+.2
    for _ in range(20):
        m=(lo+hi)/2
        if state(n,xi,eps,m,**kw).get('stable'):lo=m
        else:hi=m
    return lo-1e-3,state(n,xi,eps,lo-1e-3,**kw)
if __name__=='__main__':
    n=int(sys.argv[1]);d=n+1
    for al in map(float,sys.argv[2].split(',')):
        xi=al*d/(n-1);B=d*np.exp(-2*al/(1-al))/(2*n);old=max(0,(d-2*(n-1)*xi)/(2*n))
        for eps in map(float,sys.argv[3].split(',')):
            l2,S=best(n,xi,eps)
            if 'delta' not in S:print(n,xi,eps,'integrator failed near margin');continue
            v=S['delta']/(2*n)
            print(f'n={n} xi={xi:.4f} alpha={al} eps={eps:g} l2={l2:.3f} vB2={v:.6f} bound={B:.6f} old={old:.6f} ratio={v/B:.5f} Nend={S["N"][-1]:.2e} neg={[count(S,m) for m in(4000,16000,64000)]} logq={S["logq"]:.2f}',flush=True)
