"""Referee's own LP. For fixed (c3,d5) helicity pairs decouple: min delta_h with |int dnu J0(bq)-A_h(-q^2)|<=delta_h A_h(0), nu>=0.
Golden section in d5 at each c3. NUMERICAL upper-side check that |t|<=36 is not usefully excluded. The last number is a crude
repaired dual bound; negative means nothing certified. The verified certificates are in ref_global.py and ref_checks.py."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys,numpy as np; from scipy.optimize import linprog; from scipy.special import j0; from multiprocessing import Pool
from ref_certificate import C
C=dict(C); C['02']=np.array([[2,-1/3,0],[-6,2,0],[0,0,0],[0,0,0.]]); H=list(C)
def Aq(h,q,c3,d5): return (np.array([1,c3,c3*c3,d5])@C[h])@np.array([1/(1+q*q),0*q+1,-q*q])
def grids(Q):
    n=int(16+1.2*Q*8/np.pi); q=np.concatenate([[0],Q*(1-np.cos(np.pi*(np.arange(n)+.5)/n))/2,[Q]])
    b=np.concatenate([[0],np.geomspace(.003,.05,12),np.arange(.06,5,.1/Q**.5/2),np.arange(5,26,.12)]); return q,b
fine=np.concatenate([np.linspace(0,60,60001),np.linspace(60,2000,20001)])
def channel(h,Q,c3,d5,dual=False):
    q,b=grids(Q);a=Aq(h,q,c3,d5)
    if a[0]<=0: return 9.,0
    a=a/a[0];J=j0(np.outer(q,b));o=np.ones((len(q),1))
    r=linprog(np.r_[np.zeros(len(b)),1],A_ub=np.block([[J,-o],[-J,-o]]),b_ub=np.r_[a,-a],bounds=[(0,None)]*(len(b)+1),method='highs')
    if r.status: return np.nan,0
    if not dual: return r.x[-1],0
    y=-r.ineqlin.marginals;n=len(q);mu=y[:n]-y[n:]          # sum mu J>=0 , sum mu a = -delta
    nz=np.abs(mu)>1e-12;mm=(j0(np.outer(fine,q[nz]))@mu[nz]).min();mu[0]+=max(0,-mm)+1e-9
    return r.x[-1],-(mu@a)/np.abs(mu).sum()
def worst(Q,c3,d5,dual=False):
    v=[channel(h,Q,c3,d5,dual) for h in H];return max(x[0] for x in v),max(x[1] for x in v)
def point(a):
    Q,c3=a;g=(5**.5-1)/2;c=-(1-4*c3+36*c3*c3)/64;lo,hi=c-.012,c+.012;f=lambda d:worst(Q,c3,d)[0]
    x1,x2=hi-g*(hi-lo),lo+g*(hi-lo);f1,f2=f(x1),f(x2)
    for _ in range(17):
        if f1<f2: hi,x2,f2=x2,x1,f1;x1=hi-g*(hi-lo);f1=f(x1)
        else: lo,x1,f1=x1,x2,f2;x2=lo+g*(hi-lo);f2=f(x2)
    d=(lo+hi)/2;return (Q*Q,c3,d)+worst(Q,c3,d,True)
if __name__=="__main__":
    for T,cs in((36,(.184,.186,.187,.188)),):
        with Pool(4) as P: 
            for r in P.imap(point,[(T**.5,c) for c in cs]): print("|t|max=%.0f c3=%.3f best d5=%.5f delta_LP=%.2e certified lower bound at this point=%.2e"%r,flush=True)
