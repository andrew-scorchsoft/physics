"""Referee 1. Flat expanding universes: strengths, Theorem A, the 1/d^2 remark, first-order no-go, Lemma 2, section 5, and
the strength at FINITE density (exact volumes of thick intervals, no thin limit)."""
import numpy as np, importlib.util, sys
from math import factorial,lgamma,exp,sqrt,pi
from scipy.integrate import solve_ivp,quad
from scipy.special import beta,gammaln
sp=importlib.util.spec_from_file_location('rays',__file__.replace('-frw','-rays')); R1=importlib.util.module_from_spec(sp); sp.loader.exec_module(R1)
G4,T2=R1.G4,R1.T2
gx,gw=np.polynomial.legendre.leggauss(40); gx=(gx+1)/2; gw=gw/2
def segs(brk,lo,hi): e=[lo]+[b for b in brk if lo<b<hi]+[hi]; return list(zip(e,e[1:]))
def nodes(brk,lo,hi):
    x=np.concatenate([a+(b-a)*gx for a,b in segs(brk,lo,hi)]); w=np.concatenate([(b-a)*gw for a,b in segs(brk,lo,hi)]); return x,w
def frw(a,W=G4,brk=()):
    x,w=nodes(brk,0,1); A=6*np.sum(w*x*(1-x)*a(x)**4)
    def sub(lo,hi): v,u=nodes(brk,lo,hi); return 6*np.sum(u*(v-lo)*(hi-v)*a(v)**4)/(hi-lo)   # =(hi-lo)^2 * mean
    L=np.array([sub(0,t) for t in x]); U=np.array([sub(t,1) for t in x])
    q={k:np.sum(w*x*(1-x)*a(x)**4*(L**k[0]*U**k[1]+L**k[1]*U**k[0]))/2/beta(2+2*k[0],2+2*k[1])/A**(1+sum(k)) for k in W}
    R=float(a(np.array(0.))*a(np.array(1.))/np.sqrt(A)); return R,q,R*sum(c*q[k] for k,c in W.items())
Om=.315; h=.674; Or=2.4728e-5/h**2*(1+.22710731766*3.046)
def ours(z):
    H=lambda a:np.sqrt(Or+Om*a+(1-Om-Or)*a**4); D=quad(lambda a:1/H(a),1/(1+z),1,epsabs=1e-13)[0]
    s=solve_ivp(lambda t,y:[H(y[0])*D],[0,1],[1/(1+z)],method='DOP853',rtol=1e-13,atol=1e-15,dense_output=True).sol
    return (lambda t:s(np.asarray(t,float).ravel())[0].reshape(np.shape(t))),D
if __name__=="__main__":
    print('--- 5. our universe: links and G4 from the a^4 formulas, and again from the tide -a_ll/a along the affine ray')
    for z in(.5,1,2,3,5):
        a,D=ours(z); R,q,S=frw(a)
        # affine route: l=int a^2; tide from H: with l'=a^2, a_l = a'/a^2 ; a'=D*H(a)
        s=solve_ivp(lambda t,y:[a(np.array(t))**2],[0,1],[0.],method='DOP853',rtol=1e-13,atol=1e-15,dense_output=True); L=s.y[0,-1]
        F=lambda x:Or*x**-4+Om*x**-3+(1-Om-Or)      # (a'/a^2)^2 /D^2 = H^2 ; a_l=H; a_ll = H H_a a' /a'... = (1/2) dF/da * D^2 ... per a_l
        def f(t,y): return [y[1],.5*D*D*(-4*Or*y[0]**-5-3*Om*y[0]**-4)]   # a_ll = d(H)/dl = H_a a_l = (1/2)(H^2)_a
        a0=1/(1+z); so=solve_ivp(f,[0,L],[a0,D*sqrt(F(a0))],method='DOP853',rtol=1e-13,atol=1e-15,dense_output=True).sol
        ray=R1.Ray(lambda w:-L*L*f(0,so(w*L))[1]/so(w*L)[0]*np.eye(2)); X,qq=R1.means(ray); S2=sum(c*qq[k] for k,c in G4.items())/X
        print('  z=%-3g links %.5f %.5f   G4 %.5f %.5f'%(z,R,1/X,S,S2))
    print('--- 6. Theorem A: 1/a = 1 for w>d, convex, 2 at w=0 [1/a=1+(1-w/d)^3 there]')
    for d in(.3,.1,.03,.01):
        a=lambda w,d=d:1/(1+np.clip(1-w/d,0,None)**3); R,q,S=frw(a,brk=(d,))
        k=(1/R-1)/(q[1,0]-1); r3=R*(1+k*(q[1,0]-1))
        print('  d=%.2f links %.4f G4 %.4f | q10-1 = %.3e = %.2f d^2 | two-term rule 1+k(q10-1) at n=3: k=%.3g gives strength %.6f'%(d,R,S,q[1,0]-1,(q[1,0]-1)/d**2,k,r3))
    print('   plain radiation, a from e to 1: links, G4 :',[(e,)+tuple(round(float(v),4) for v in np.array(frw(lambda w,e=e:e+(1-e)*w,brk=(e,5*e,20*e) if e<.05 else ()),dtype=object)[[0,2]]) for e in(.25,.1,.03,.01,.001)])
    print('--- 7. Lemma 2: X exp(..) bound. ratio 2 sqrt m exp(-sqrt(m/c)) Phi(m) * R, tide route, non-commuting tide')
    r=R1.Ray(R1.rot(.8,1.6,5.)); N=600; xs=(1-np.cos(np.pi*np.arange(N+1)/N))/2
    X,_=R1.means(r); B=float(r.b(np.array(1.),np.array(0.))); c=(X*B)**2
    t=np.linspace(0,1,2001); T,Sg=np.meshgrid(t[::1],t[::1],indexing='ij')
    P,Q=r.M(t); E=np.einsum('iab,jcb->ijac',Q,P)-np.einsum('iab,jcb->ijac',P,Q); bm=np.sqrt(np.clip(np.linalg.det(E),0,None)); bm=np.tril(bm,-1)
    hh=t[1]
    for lam in(25,100,400,1600):
        Psi=np.zeros(len(t))
        for i in range(1,len(t)): Psi[i]=bm[i,0]+lam*hh*(bm[i,1:i]@Psi[1:i])     # trapezoid, b(t,t)=0, Psi(0)=0
        m=lam*c; print('  m/c=%5d : R * 2 sqrt(m) exp(-sqrt(m/c)) Phi(m) = %.5f'%(lam,2*sqrt(m)*exp(-sqrt(lam))*Psi[-1]/B/X))
    print('--- section 5: ratio a_x a_y * int_0^inf psi(1;-u^2)du / (pi/2) (improper integral)')
    for z in(1,2):
        a,D=ours(z); I=quad(lambda w:float(a(np.array(w)))**2,0,1)[0]
        us=np.linspace(0,400,8001); y0=np.concatenate([np.zeros(len(us)),np.ones(len(us))])
        def g(t,y): n=len(us); return np.concatenate([y[n:],-us**2*float(a(np.array(t)))**4*y[:n]])
        psi=solve_ivp(g,[0,1],y0,rtol=1e-9,atol=1e-12,method='DOP853').y[:len(us),-1]
        W=np.exp(-(us/90)**4); print('  z=%g  %.4f    int|psi| to u=100,200,400: %s'%(z,a(np.array(0.))*np.trapezoid(psi*W,us)/(pi/2),[round(float(np.trapezoid(abs(psi[us<=k]),us[us<=k])),3) for k in(100,200,400)]))
