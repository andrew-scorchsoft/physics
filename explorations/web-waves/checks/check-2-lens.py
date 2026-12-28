"""Check 2, item 1. Thin-lens test of first-order (matter) and second-order (empty space) accuracy. Own code.
Matter: 1/a = 1 + eps f(w), f_u(w) = max(u-w,0), a thin sheet of matter crossed a fraction u along the ray.
In the conformal frame the order is flat and points have density 6w(1-w)a^4, so everything is an exact one-dimensional average.
Right answer: X'(f_u) = u-2u^3+u^4.   Bound proved in check-2.md: |rule'| <= 4 sqrt(Var f_u) sum g_n sqrt(n) |F_n|_rms."""
import numpy as np
from math import comb,factorial
from scipy.special import beta
from scipy.optimize import linprog
G4={(0,0):9251/192,(1,0):-2217/16,(2,0):3795/28,(3,0):-19305/448,(2,2):-715/672}
T3={(0,0):25/4,(1,0):-21/4}
gx,gw=np.polynomial.legendre.leggauss(40); gx=(gx+1)/2; gw=gw/2
KX=lambda u:u-2*u**3+u**4
def ramp0(u):   # E (u-w)+ for w ~ 6w(1-w)
    u=np.clip(u,0,None); return np.where(u<1,u**3-u**4/2,u-.5)
VAR=lambda u:u**4/2-u**5/5-ramp0(u)**2      # variance of (u-w)+
def Kq(j,k,us):
    """first-order response of the normalised pattern q_jk (j points below, k above a point) to f_u"""
    out=[]
    for u in us:
        def one(j,k):
            t=0
            for a,b in((0,u),(u,1)):
                z=a+(b-a)*gx; wt=(b-a)*gw*z**(1+2*j)*(1-z)**(1+2*k)/beta(2+2*j,2+2*k)
                f=np.clip(u-z,0,None); lo=z*ramp0(u/z)          # f at a point z*B
                up=(1-z)*ramp0((u-z)/(1-z))                       # f at a point z+(1-z)*B
                t+=np.sum(wt*(f+j*lo+k*up))
            return -4*(t-(1+j+k)*ramp0(u))
        out.append((one(j,k)+one(k,j))/2)
    return np.array(out)
def KF(W,us): return sum(c*Kq(*p,us) for p,c in W.items() if p!=(0,0))
# ---- empty space: impulsive wave eps*diag(1,-1) at w=u. b(t,s) in closed form, any eps with eps*u(1-u)<1
def vac(W,ep,u):
    b=lambda t,s:np.sqrt((t-s)**2-ep**2*(np.clip(t-u,0,None)*np.clip(u-s,0,None))**2)
    def c(lo,hi):
        s=0; e=[lo,u,hi] if lo<u<hi else [lo,hi]
        for a,d in zip(e,e[1:]): v=a+(d-a)*gx; s+=(d-a)*np.sum(gw*b(hi,v)*b(v,lo))
        return 6*s/b(hi,lo)/(hi-lo)**2
    B=b(1.,0.); C=c(0.,1.); q={p:0. for p in W}
    for a,d in((0,u),(u,1)):
        w=a+(d-a)*gx; de=b(1.,w)*b(w,0.)/B; L=np.array([x*x*c(0.,x) for x in w]); U=np.array([(1-x)**2*c(x,1.) for x in w])
        for j,k in W: q[j,k]+=(d-a)*np.sum(gw*de*(L**j*U**k+L**k*U**j)/2)
    return np.sqrt(C)/B, sum(cf*q[j,k]/beta(2+2*j,2+2*k)/C**(1+j+k) for (j,k),cf in W.items())
def flat(n,N,rng):
    """N flat intervals of n points; returns below/above counts and the light-cone fraction w of each point"""
    m=0; P=[]
    while m<N*n:
        t=rng.random(8*N*n+1000); x=rng.random((len(t),3))-.5; r=np.sqrt((x**2).sum(1)); k=r<np.minimum(t,1-t); P.append(np.c_[t[k],x[k]]); m+=k.sum()
    P=np.concatenate(P)[:N*n].reshape(N,n,4); d=P[:,:,None]-P[:,None]; rel=d[...,0]>np.sqrt((d[...,1:]**2).sum(-1))
    return rel.sum(2),rel.sum(1),(P[...,0]+P[...,1])
def qhat(lo,up,n,j,k):
    C=lambda m,r:np.prod([m-i for i in range(r)],axis=0)/factorial(r) if r else np.ones(m.shape)
    s=(C(lo,j)*C(up,k)+C(lo,k)*C(up,j)).sum(1)/2
    return s/(n*comb(n-1,j)*comb(n-1-j,k))/(6*beta(2+2*j,2+2*k)*2*factorial(2*j)*factorial(2*k)/factorial(2*j+2*k+2))   # flat chance of the pattern
if __name__=="__main__":
    us=np.array([.5,.3,.2,.1,.05,.02,.01])
    print('--- A. thin sheet of matter at u: response per unit eps, divided by u'); print('u      ',us); print('needed ',np.round(KX(us)/us,4))
    for nm,W in(('G4',G4),('3-pt',T3)): print('%-7s'%nm,np.round(KF(W,us)/us,4)); 
    print('G4 response/u^3 (finite window: should level off)',np.round(KF(G4,us)/us**3,2))
    # steady tide T=1 means f''=1/2; integrate the sheets
    v,wv=np.polynomial.legendre.leggauss(60); v=(v+1)/2; wv=wv/2
    print('steady tide: X %.6f (1/10)  q10 %.6f (-2/105=%.6f)  q22 %.6f (-6/65=%.6f)'%((wv*KX(v)).sum()/2,(wv*Kq(1,0,v)).sum()/2,-2/105,(wv*Kq(2,2,v)).sum()/2,-6/65))
    for m in(2,6): print('tide 1+cos(%d pi w): G4 strength error per eps %+.4f'%(m,(wv*(KF(G4,v)-KX(v))*(1+np.cos(m*np.pi*v))).sum()/2))
    print('--- B. empty space, impulsive wave at u, eps=0.2: (X-1)/(eps u)^2 -> 1/2, rule goes as eps^2 u^3')
    for u in(.3,.1,.03,.01,.003,.001): X,s=vac(G4,.2,u); print('  u=%.3f  needed %.4f  G4 %+.5f  G4/(eps^2 u^3) %+.3f'%(u,(X-1)/(.2*u)**2,(s-1)/(.2*u)**2,(s-1)/(.04*u**3)))
    print('   strong wave, eps u = 0.8 (still no focal point): strength of G4 and links')
    for u in(.1,.03,.01,.003): X,s=vac(G4,.8/u,u); print('  u=%.3f  X %.4f  G4 sum %.4f  strength %.4f  links %.4f'%(u,X,s,s/X,1/X))
    print('--- C. sprinkled check of the kernels: E[q Sum score] on flat intervals, n=8, u=.5')
    rng=np.random.default_rng(77); acc=[]
    for _ in range(1500):
        lo,up,w=flat(8,20000,rng); sc=-4*(np.clip(.5-w,0,None)-ramp0(np.array(.5))).sum(1); acc.append([((qhat(lo,up,8,*p)-1)*sc).mean() for p in((1,0),(2,0),(2,2))])
    acc=np.array(acc); print('  sprinkled',np.round(acc.mean(0),4),'+-',np.round(acc.std(0)/1500**.5,4),' exact',[round(float(Kq(*p,[.5])[0]),4) for p in((1,0),(2,0),(2,2))])
    print('--- D. best first-order error against points and weight size')
    print('  Error = strength error per eps for the worst tide with 0<=|f\'\'|<=1. Plain links: %.4f'%((wv*KX(v)).sum()))
    pats=[(1,0),(2,0),(1,1),(3,0),(2,1),(4,0),(3,1),(2,2),(5,0),(6,0)]; Kp=np.array([Kq(*p,v) for p in pats]); sd=np.sqrt(np.clip(VAR(v),0,None))
    def bound(W): return (wv*np.clip(KX(v)-4*W*sd,0,None)).sum()      # W = sqrt(n)*rms(F)
    def best(cov,n,lam):  # minimise L1 error by reweighted least squares + lam*n*noise^2
        r=np.ones(len(v))
        for _ in range(60):
            A=(Kp*wv*r)@Kp.T+lam*n*cov; c=np.linalg.solve(A+1e-13*np.eye(len(A)),(Kp*wv*r)@KX(v)); e=KX(v)-c@Kp; r=1/np.maximum(abs(e),1e-5)
        return c,(wv*abs(e)).sum(),np.sqrt(c@cov@c)
    for n,N in((10,60000),(30,20000),(100,4000),(300,600)):
        q=[]; left=N
        while left>0: m=min(left,max(1,int(2e6/n**2))); lo,up,_=flat(n,m,rng); q.append(np.array([qhat(lo,up,n,*p) for p in pats])); left-=m
        Q=np.concatenate(q,1); cov=np.cov(Q); print('  n=%d   flat means of the patterns (should be 1): %.3f to %.3f'%(n,Q.mean(1).min(),Q.mean(1).max()))
        for lam in(1e-3,1e-4,1e-5,1e-6,1e-7,1e-8):
            c,e,s=best(cov,n,lam); print('    one-size rule: rms weight %7.3f  sqrt(n)*rms %7.2f  error %.5f  proved floor %.1e'%(s,s*n**.5,e,bound(s*n**.5)))
    print('--- E. three points can match any ONE profile: exact kernel of q_10')
    import sympy as sp
    u,z,x=sp.symbols('u z x',positive=True); r0=lambda t:t**3-t**4/2          # E(t-B)+ for t<1; = t-1/2 above 1
    bt=lambda a,b:sp.gamma(a)*sp.gamma(b)/sp.gamma(a+b)
    I=lambda f,a,b:sp.integrate(sp.expand(f),(z,a,b))
    t=(I(z**3*(1-z)*((u-z)+(u-z/2)),0,u)+sp.integrate(sp.expand(z**3*(1-z)*z*(u**3/z**3-u**4/z**4/2)),(z,u,1)))/bt(4,2)
    K=sp.factor(sp.simplify(-4*(t-2*r0(u)))); K=(K+K.subs(u,1-u))/2; K=sp.factor(sp.expand(K)); print('   K_10(u) =',K,'  integral/2 =',sp.integrate(K,(u,0,1))/2,' at u=.3: %.5f vs %.5f'%(K.subs(u,.3),Kq(1,0,[.3])[0]))
