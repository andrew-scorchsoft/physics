import os;os.environ['OPENBLAS_NUM_THREADS']='1'
from em import *
from scipy.linalg import eigh
def bary(x,xx):
    n=len(x);w=np.ones(n);w[0]=w[-1]=.5;w*=(-1.)**np.arange(n)
    d=xx[:,None]-x[None];M=w/d;return M/M.sum(1)[:,None]
class Weak:
    def __init__(k,gr,ng=60,nb=16):
        k.gr=gr;xs,ws=np.polynomial.legendre.leggauss(ng);s=(xs+1)/2;t=(xs+1)*np.pi/4
        k.Bs,k.Bt=bary(gr.s,s),bary(gr.t,t);k.s,k.t=s,t;k.W=np.outer(ws/2,ws*np.pi/4).ravel()
        k.S,k.T=[w.ravel() for w in np.meshgrid(s,t,indexing='ij')]
    def ip(k,f):return (k.Bs@f.reshape(k.gr.ns,k.gr.nt)@k.Bt.T).ravel()
def onset(gr,u,D,wk,nr=18,nt=12,lam=None):
    if lam is None: lam=hess(gr,u)[4]
    """min q: int N sqrt(h)(h^ij d d + m2 psi^2) / int sqrt(h)/N A^2 psi^2 ; psi=(2z/(1+rho^2... ))^D * poly"""
    S,T=wk.S,wk.T;Q=[wk.ip(u[k]) for k in range(6)];rho=S/(1-S);c=np.cos(T);si=np.sin(T);m2=D*(D-3)
    cf=1/(rho*c)**2;dr=1/(1-S)**2
    hss=cf*Q[1]*dr**2;htt=cf*rho**2*Q[2];hst=cf*rho*Q[4]*dr;hpp=cf*rho**2*si**2*Q[3];det=hss*htt-hst**2
    N=np.sqrt(cf*Q[0]);sq=np.sqrt(det*hpp)
    B0=(2*lam*rho*c/(lam**2+rho**2))**D;Bs=B0*D*(1/rho-2*rho/(lam**2+rho**2))*dr;Bt=B0*D*(-np.tan(T))
    # basis: chebyshev in s(1-s)-like variable w=(rho^2-1)/(rho^2+1)?? use cheb in s and even poly in cos theta
    xs=2*wk.s/(wk.s+lam*(1-wk.s))-1;dxs=lam/(wk.s+lam*(1-wk.s))**2;ct=2*np.cos(wk.t)-1
    from numpy.polynomial import chebyshev as C
    Vs=C.chebvander(xs,nr-1);dVs=np.stack([C.chebval(xs,C.chebder(np.eye(nr)[i])) if i else 0*xs for i in range(nr)],1)*2*dxs[:,None]
    Vt=C.chebvander(ct,nt-1);dVt=np.stack([C.chebval(ct,C.chebder(np.eye(nt)[i])) if i else 0*ct for i in range(nt)],1)*(-2*np.sin(wk.t))[:,None]
    V=np.kron(Vs,Vt);Vds=np.kron(dVs,Vt);Vdt=np.kron(Vs,dVt)
    f=B0[:,None]*V;fs=Bs[:,None]*V+B0[:,None]*Vds;ft=Bt[:,None]*V+B0[:,None]*Vdt
    w=wk.W*N*sq
    K=fs.T@((w*htt/det)[:,None]*fs)+ft.T@((w*hss/det)[:,None]*ft)-fs.T@((w*hst/det)[:,None]*ft)-ft.T@((w*hst/det)[:,None]*fs)+m2*f.T@(w[:,None]*f)
    Mm=f.T@((w*Q[5]**2/N**2)[:,None]*f)
    # regularise: Maxwell mass
    d=1/np.sqrt(np.diag(K)+1e-300);K=K*d[:,None]*d;Mm=Mm*d[:,None]*d
    e,U=np.linalg.eigh((K+K.T)/2);k=e>1e-12*e.max();Y=U[:,k]/np.sqrt(e[k])
    lam=np.linalg.eigvalsh(Y.T@Mm@Y)
    return 1/np.sqrt(lam[-1])
def hess(gr,u,wk=None):
    """max of P on axis, proper Hessian eigenvalues -(P;zz)/P,-(P;xx)/P (axis), |grad lnN|, trace"""
    from scipy.optimize import minimize_scalar
    n,nt=gr.ns,gr.nt
    ax=lambda f:f.reshape(n,nt)[:,0]
    ev=lambda f,s:(bary(gr.s,np.array([s]))@ax(f))[0]
    lnN=lambda s:-np.log(s/(1-s))+.5*np.log(ev(u[0],s));P=lambda s:ev(u[5],s)/np.exp(lnN(s))
    ss=np.linspace(.05,.95,200)+1e-7;s=ss[np.argmax([P(x) for x in ss])];r=minimize_scalar(lambda x:-P(x),bounds=(s-.01,s+.01),method='bounded',options=dict(xatol=1e-10));s=r.x
    # second derivs via jets of A,Q1
    rho=s/(1-s);dr=1/(1-s)**2
    A=[ev(L@u[5],s) for L in gr.L];q=[ev(L@u[0],s) for L in gr.L];Q2=[ev(L@u[1],s) for L in gr.L]
    # lnN jets
    f=lambda x:P(x);h=1e-3;Ps=(f(s+h)-f(s-h))/(2*h);Pss=(f(s+h)+f(s-h)-2*f(s))/h**2
    gss=dr**2/rho**2*Q2[0];lnp=Pss/gss   # at crit point Hessian=second deriv
    # theta: lnN_tt = 1/cos^2 ->1 at 0 : N=1/(rho cos) sqrt q
    N=np.exp(lnN(s));lntt=1+.5*q[5]/q[0];Ptt=A[5]/N-P(s)*lntt;htt=Ptt/ev(u[2],s)
    u1=(-(1/(s*(1-s)))+.5*q[1]/q[0])/np.sqrt(gss)
    p=P(s);return p,-lnp/p,-htt/p,u1,s/(1-s)
