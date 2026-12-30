"""Dual certificates for bimetric gravity from the elastic twice-subtracted sum rules, massless pole and D=4 log included.
a_h(-q^2)=int_0^L dmu_h(b) J0(bq), mu_h>=0 (s0>>|t|). Functional: sum_h int_0^{q1} q dq phi_h(q) a_h, phi_h=(1-u)^2 poly(u), u=q/q1, with Hankel transform >=0 for ALL b.
Massless exchange, impact parameters cut at b<L: Q(1-J0(qL))/q^2 -> phi(0)[log(L q1/2)+gamma]+int(phi-phi(0))/u.  Excluded if total<0.
Exact sum rules from exact.py (m=1, 1/Mg^2+1/Mf^2=1, x=1/Mg^2, massless coupling Q=x(1-x))."""
import numpy as np;from scipy.optimize import linprog;from scipy.special import j0
g0=np.euler_gamma
def rules(c3,x):
    """h: (P, c0, c1, d5-part c0, d5-part c1)"""
    A,Bv=1+x-6*c3,(1+4*x-12*c3)/4;d=4*c3-1
    return {'00':(A*A,-2/9*(180*c3**2-102*c3+11),(36*c3**2-4*c3*x+x)/6,32/3,32/3),
     '10':(A*Bv,(-432*c3**2+48*c3*x+288*c3-12*x-17)/48,(144*c3**2+24*c3+1)/96,8,4),
     '11':(Bv*Bv,-(192*c3**2-120*c3+11)/16,9*d*d/64,6,0),
     '20':((2*x-1)*A,(12*c3*x-6*c3-3*x+2)/3,0,0,0),'21':((2*x-1)*Bv,0,0,0,0),'22':((2*x-1)**2,0,0,0,0)}
K=14;_u,_w=np.polynomial.legendre.leggauss(400);U=(_u+1)/2;W=_w/2
from numpy.polynomial import chebyshev as Ch
BAS=np.array([(1-U)**2*Ch.chebval(2*U-1,np.eye(K)[k]) for k in range(K)])     # (K,nu)
AT0=np.array([Ch.chebval(-1.,np.eye(K)[k]) for k in range(K)])
SL=np.array([-2*Ch.chebval(-1.,np.eye(K)[k])+2*Ch.chebval(-1.,Ch.chebder(np.eye(K)[k])) for k in range(K)])  # phi'(0)
beta=np.concatenate([np.arange(0,60,.15),np.arange(60,260,.5)]);HT=(j0(np.outer(beta,U))*W*U)@BAS.T   # phihat(beta)
scale=(1+beta)**3;HTs=HT*scale[:,None]
LOGP=np.array([(W*(b-a)/U).sum() for b,a in zip(BAS,AT0)])
def action(q1,x,L,r,Q):
    P,c0,c1,e0,e1=r;q=q1*U;m=lambda f:BAS@(W*U*f)*q1**2
    lg=AT0*(np.log(L*q1/2)+g0)+LOGP
    if L*q1<250: lg=BAS@(W*(1-j0(L*q))/U)      # exact; for larger L the neglected oscillation is far beyond the resolution of the basis
    return P*m(1/(1+q*q))+c0*m(1+0*U)-c1*m(q*q)+Q*lg, e0*m(1+0*U)-e1*m(q*q)
def certificate(q1,x,L,c3,chs=('00','10','11','20','22'),d5=None,s0=None):
    """minimise the total over normalised functionals; negative = excluded for every d5 (or the given d5).
    s0 given: also use the thrice-subtracted rule a_3(11->11)=-(3/32)(1-4c3)^2, |a_3 smeared|<=a_2(11) smeared/s0"""
    R=rules(c3,x);Q=x*(1-x);nc=len(chs);n=(nc+(s0 is not None))*K;c=np.zeros(n);e=np.zeros(n);Au=[];nrm=np.zeros(n)
    m2=BAS@(W*U)*q1**2;psi=slice(nc*K,n)
    for i,h in enumerate(chs):
        a,b=action(q1,x,L,R[h],Q);sl=slice(i*K,(i+1)*K);c[sl]=a;e[sl]=b;nrm[sl]=HT.T@np.gradient(beta)
        for sg in((1,-1) if s0 and h=='11' else (0,)):
            M=np.zeros((len(beta)+1,n));M[:-1,sl]=-HTs;M[-1,sl]=SL
            if sg: M[:-1,psi]=-sg*HTs;M[-1,psi]=sg*SL
            Au.append(M)
    if s0: c[psi]=-s0*3/32*(1-4*c3)**2*m2
    Ae=[nrm];be=[1.]
    if d5 is None: Ae.append(e);be.append(0.)
    else: c=c+d5*e
    r=linprog(c,A_ub=np.vstack(Au),b_ub=np.zeros(sum(len(a) for a in Au)),A_eq=np.array(Ae),b_eq=be,bounds=[(-1e6,1e6)]*n,method='highs')
    return (r.fun,r.x) if r.status==0 else (np.nan,None)
def bis(f,lo,hi,tol=1.02):
    """smallest value at which f (monotone) is True"""
    if not f(hi): return np.inf
    if f(lo): return lo
    while hi/lo>tol:
        m=np.sqrt(lo*hi)
        if f(m): hi=m
        else: lo=m
    return hi
def Tmax(x,logL,c3,**k): return bis(lambda T:certificate(T**.5,x,np.exp(logL),c3,**k)[0]<-1e-8,.5,6400)
def Smax(x,logL,c3,ratio=10.,**k): return bis(lambda s:certificate((s/ratio)**.5,x,np.exp(logL),c3,s0=s,**k)[0]<-1e-8,5,64000)
def job(a):
    x,l,c=a;return Tmax(x,l,c),Smax(x,l,c)
if __name__=="__main__":
    from multiprocessing import Pool
    cs=[-1,-.5,-.2,0,.1,.15,.2,.225,.24,.25,.26,.275,.3,.35,.5,1.];xs=[(1.,3),(.99,75),(.9,75),(.5,10),(.5,75),(.5,140),(.1,75),(.01,75)]
    print("c3:",cs)
    with Pool(4) as P:
        r=P.map(job,[(x,l,c) for x,l in xs for c in cs],chunksize=2)
    for i,(x,l) in enumerate(xs):
        v=r[i*len(cs):(i+1)*len(cs)];print("x=%.2f log(mL)=%d\n  max|t|/m^2 (a2 only):"%(x,l),[round(float(a),1) for a,_ in v],"\n  max s0/m^2 (a2,a3,|t|<s0/10):",[round(float(b)) for _,b in v],flush=True)
