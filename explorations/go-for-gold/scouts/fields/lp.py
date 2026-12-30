"""How well can a positive measure in impact parameter, A(-q^2)=int dmu(b) J0(b q), mimic dRGT for q in [0,qmax] ONLY?
qmax<2 (units of m) keeps t inside the range -4m^2<t<=0 that 2607.15507 accepts. delta = needed relative departure from dRGT.
extra=True lets each helicity channel have a free EFT correction e2 t^2+e3 t^3 bounded by X:
|e_n| <= A-slope-scale * (m^2/M^2)^(n-1); see scan."""
import numpy as np, sys
from scipy.optimize import linprog
from scipy.special import j0
q=lambda qm,n: qm*np.sin(np.pi/2*np.arange(n)/(n-1))
# b<=25/m: convergence of the dispersive integral for 0<t<m^2 forces mu to fall like exp(-m b), so the tail beyond 25/m is <1e-10
bs=np.concatenate([[0],np.geomspace(.004,.05,10),np.arange(.06,6,.04),np.arange(6,25.1,.15)])
def chan(h,F,c3):
    """return base(t), d5-coefficient(t) as (P,a0,a1)"""
    C=F[h]; return C[0]+c3*C[1]+c3**2*C[2], C[3]
ev=lambda c,t: c[0]/(1-t)+c[1]+c[2]*t
def feasible(F,c3,delta,qm=1.95,nq=None,hs=((0,0),(0,1),(1,1))):
    nq=nq or int(12+25*qm/np.pi*1.5)   # resolve every oscillation, no aliasing
    qq=q(qm,nq);t=-qq**2;J=j0(np.outer(qq,bs));nb=len(bs);n=len(hs)*nb+1
    Au=[];bu=[]
    for i,h in enumerate(hs):
        b,d=chan(h,F,c3);p0,d0=ev(b,t),ev(d,t);n0,nd=ev(b,0.),ev(d,0.)
        for sg in(1,-1):
            R=np.zeros((nq,n));R[:,i*nb:(i+1)*nb]=sg*J;R[:,-1]=-sg*d0-delta*nd
            Au.append(R);bu.append(sg*p0+delta*n0)
    r=linprog(np.zeros(n),A_ub=np.vstack(Au),b_ub=np.concatenate(bu),bounds=[(0,None)]*(n-1)+[(-3,3)],method='highs',
              options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
    return r.status==0, (r.x[-1] if r.status==0 else None)
def dmin(F,c3,**k):
    lo,hi=-9.,0.
    if not feasible(F,c3,1.,**k)[0]: return np.nan,None
    d5=None
    for _ in range(14):
        m=(lo+hi)/2;ok,x=feasible(F,c3,10**m,**k)
        if ok: hi=m;d5=x
        else: lo=m
    return 10**hi,d5
