"""Referee 1. Mean strengths for any ray, from the Jacobi matrix of an arbitrary symmetric 2x2 tide A(w), solved as an ODE.
Checks: (1) det Q identity with non-commuting tides; (2) sprinkled plane-wave intervals, order tested point by point;
(3) G4 error against ray length; (4) weak but WIGGLING tides, where 'second order in curvature' fails;
(5) our universe; (6) Theorem A and the 1/d^2 remark; (7) Lemma 2 as a two-sided bound."""
import numpy as np
from math import factorial
from scipy.integrate import solve_ivp, quad
from scipy.special import beta
G4={(0,0):9251/192,(1,0):-2217/16,(2,0):3795/28,(3,0):-19305/448,(2,2):-715/672}
T2={(0,0):25/4,(1,0):-21/4}
class Ray:
    """tide A(w) -> b(t,s) for all t>s, by E(t,s)=Q(t)P(s)^T-P(t)Q(s)^T"""
    def __init__(self,A,brk=()):
        f=lambda t,y:np.concatenate([y[8:],-(A(t)@y[:8].reshape(2,4)).ravel()])
        y0=np.concatenate([np.hstack([np.eye(2),np.zeros((2,2))]).ravel(),np.hstack([np.zeros((2,2)),np.eye(2)]).ravel()])
        self.pc=[];e=[0,*brk,1]
        for a,b in zip(e,e[1:]):
            s=solve_ivp(f,[a,b],y0,method='DOP853',rtol=2.3e-14,atol=1e-16,dense_output=True,max_step=.02); self.pc.append((a,b,s.sol)); y0=s.y[:,-1]
    def M(self,t):
        t=np.asarray(t,float); out=np.empty((16,t.size)); u=t.ravel()
        for a,b,s in self.pc:
            m=(u>=a)&(u<=b)
            if m.any(): out[:,m]=s(u[m])
        z=out[:8].reshape(2,4,-1); return np.moveaxis(z[:,:2],2,0).reshape(t.shape+(2,2)),np.moveaxis(z[:,2:],2,0).reshape(t.shape+(2,2))
    def E(self,t,s):
        P1,Q1=self.M(t); P2,Q2=self.M(s); T=lambda m:np.swapaxes(m,-1,-2); return Q1@T(P2)-P1@T(Q2)
    def b(self,t,s): return np.sqrt(np.linalg.det(self.E(t,s)))
gx,gw=np.polynomial.legendre.leggauss(24); gx=(gx+1)/2; gw=gw/2
def cuts(brk,lo,hi): return [lo]+[x for x in brk if lo<x<hi]+[hi]
def cfac(r,lo,hi,brk=()):
    tot=0; B=r.b(np.array(hi),np.array(lo)); 
    for a,b in zip(cuts(brk,lo,hi),cuts(brk,lo,hi)[1:]):
        v=a+(b-a)*gx; tot+=(b-a)*np.sum(gw*r.b(np.full_like(v,hi),v)*r.b(v,np.full_like(v,lo)))
    return 6*tot/B/(hi-lo)**2*1.0
def means(r,pats=G4,brk=()):
    """X=1/R and the exact means of q_jk"""
    B=float(r.b(np.array(1.),np.array(0.))); C=cfac(r,0.,1.,brk); q={k:0. for k in pats}
    for a,b in zip(cuts(brk,0,1),cuts(brk,0,1)[1:]):
        w=a+(b-a)*gx; d=r.b(np.ones_like(w),w)*r.b(w,0*w)/B
        L=np.array([w_*w_*cfac(r,0.,w_,brk) for w_ in w]); U=np.array([(1-w_)**2*cfac(r,w_,1.,brk) for w_ in w])
        for j,k in pats: q[j,k]+=(b-a)*np.sum(gw*d*(L**j*U**k+L**k*U**j)/2)
    for j,k in pats: q[j,k]/=beta(2+2*j,2+2*k)*C**(1+j+k)
    return np.sqrt(C)/B,q
def strength(r,W,brk=()):
    X,q=means(r,W,brk); return sum(c*q[k] for k,c in W.items())/X
I2=np.eye(2); sz=np.diag([1.,-1.]); sx=np.array([[0,1.],[1,0]])
def rot(k0,k1,tw): return lambda t:k0*I2+k1*(np.cos(tw*t)*sz+np.sin(tw*t)*sx)
if __name__=="__main__":
    rng=np.random.default_rng(1)
    print('--- 1. det(S_x+S_y) = det E(1,0)/(det E(w,0) det E(1,w)), non-commuting tide')
    r=Ray(rot(.8,1.6,5.)); A=rot(.8,1.6,5.); h=1e-5
    for w in(.2,.5,.77):
        w=np.array(w); o,z=np.array(1.),np.array(0.); d=lambda f:(f(w+h)-f(w-h))/(2*h)
        Sx=d(lambda u:r.E(u,z))@np.linalg.inv(r.E(w,z)); Ey=lambda u:r.E(u,o); Sy=-d(Ey)@np.linalg.inv(Ey(w))
        print('  w=%.2f  %.8f  %.8f   asym(Sx) %.1e'%(w,np.linalg.det(Sx+Sy),np.linalg.det(r.E(o,z))/np.linalg.det(r.E(w,z))/np.linalg.det(r.E(o,w)),abs(Sx[0,1]-Sx[1,0])))
    print('--- 3. G4 error for a generic rotating tide, ray length L (tide in units of L^-2 scaled as L^2)')
    A0=lambda t:np.array([[.9+.5*t,.7-.8*t],[.7-.8*t,.1+1.1*t*t]])
    for L in(1.6,1.2,.8,.6):
        r=Ray(lambda t,L=L:L*L*A0(L*(t-.5))); X,q=means(r); g=sum(c*q[k] for k,c in G4.items())/X
        print('  L=%.1f links-1 %+.3e  G4-1 %+.3e   (G4-1)/L^6 %+.4e'%(L,1/X-1,g-1,(g-1)/L**6))
    print('--- 4. weak tides eps*f(w): G4-1 divided by eps (matter) or eps^2 (empty space)')
    for nm,f,p in[('matter, steady',lambda t:I2/2,1),('matter, 1+cos(2 pi w)',lambda t:(1+np.cos(2*np.pi*t))*I2/2,1),('matter, 1+cos(6 pi w)',lambda t:(1+np.cos(6*np.pi*t))*I2/2,1),
                  ('empty, steady',lambda t:sz,2),('empty, cos(2 pi w)',lambda t:np.cos(2*np.pi*t)*sz,2),('empty, cos(6 pi w)',lambda t:np.cos(6*np.pi*t)*sz,2),('empty, circular 6 pi',rot(0,1,6*np.pi),2)]:
        s=[]
        for ep in(.4,.2,.1):
            X,q=means(Ray(lambda t:ep*f(t))); g=sum(c*q[k] for k,c in G4.items())/X; s.append(((1/X-1)/ep**p,(g-1)/ep**p))
        print('  %-24s'%nm,' | '.join('links %+.6f G4 %+.6f'%x for x in s),' (eps=.4,.2,.1)')
