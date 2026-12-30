"""One dual certificate for the whole (c3,d5) plane. Signed weights mu_h(q_i) for pairs h=00,0+,++,0T with
  F_h(b)=sum_i mu_h(q_i)J0(b q_i) >= 0 for all b,  yet  sum_h sum_i [mu_h A_h(-q_i^2)+delta|mu_h|A_h(0)] < 0 for every c3 and d5.
So no positive measure gets within a fraction delta of dRGT. The LP maximises the negative margin (allowed region of d5: all reals).
F_h>=0 is then repaired and re-checked on a fine b grid (step .001 to b=80, then .1 to 4000, analytic tail beyond)."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys,time,numpy as np; from scipy.optimize import linprog; from scipy.special import j0; from ref_certificate import C
C=dict(C);C['0T']=np.array([[2,-1/3,0],[-6,2,0],[0,0,0],[0,0,0.]]);H=list(C)
fine=np.concatenate([np.linspace(0,80,80001),np.linspace(80,4000,40001)])
c3g=np.concatenate([np.linspace(-1,1,81),np.linspace(.12,.28,65)])
V=lambda h,q:C[h]@np.array([1/(1+q*q),0*q+1,-q*q])
def total(q,mu,delta): return sum(V(h,q)@m+delta*V(h,q)[:,0]*np.abs(m).sum() for h,m in zip(H,mu))
def solve(T,delta,nq=22,show=False):
    Q=T**.5;q=np.r_[0,Q*np.linspace(1/nq,1,nq)];n=len(q);N=2*n*len(H)
    b=np.concatenate([[0],np.arange(.01,16,.15/Q),np.arange(16,70,.3/Q)]);J=j0(np.outer(b,q));Au=[];bu=[]
    W=np.zeros((4,N))
    for i,h in enumerate(H):
        R=np.zeros((len(b),N+1));R[:,2*n*i:2*n*i+n]=-J;R[:,2*n*i+n:2*n*(i+1)]=J;Au.append(R);bu.append(np.zeros(len(b)))
        A=V(h,q);A0=A[:,:1];W[:,2*n*i:2*n*i+n]=A+delta*A0;W[:,2*n*i+n:2*n*(i+1)]=-A+delta*A0
    Au+=[np.c_[np.array([1+0*c3g,c3g,c3g**2]).T@W[:3],np.ones(len(c3g))],np.r_[W[2],0][None]];bu+=[np.zeros(len(c3g)),[0.]]
    r=linprog(np.r_[np.zeros(N),-1],A_ub=np.vstack(Au),b_ub=np.concatenate(bu),A_eq=np.array([np.r_[W[3],0],np.r_[np.ones(N),0]]),b_eq=[0,1],bounds=[(0,None)]*N+[(None,None)],method='highs')
    if r.status: return None
    x=r.x[:-1];mu=np.array([x[2*n*i:2*n*i+n]-x[2*n*i+n:2*n*(i+1)] for i in range(len(H))]);JJ=j0(np.outer(fine,q))
    mu[:,0]+=np.maximum(0,-(JJ@mu.T).min(0))+2e-6                     # 2e-6 covers curvature between fine points: step^2/8*q^2*sum|mu|
    k=H.index('0+');e=np.zeros(n);e[0]=e[-1]=1                        # 1+J0(bQ)>=0 has negative d5 coefficient: cancels the residual
    for _ in range(60): mu[k]-=total(q,mu,delta)[3]/total(q,[0*e,e,0*e,0*e],delta)[3]*e
    S=total(q,mu,delta);top=S[0]-S[1]**2/4/S[2] if S[2]<0 else np.inf
    tail=all(m[0]>((np.abs(m[1:])/np.sqrt(q[1:])).sum()*(2/np.pi/4000)**.5*1.01) for m in mu)
    if show:
        for h,m in zip(H,mu): print("   ",h," ".join("q=%.3f:%+.6f"%(a,z) for a,z in zip(q,m) if abs(z)>1e-5))
    return top,(JJ@mu.T).min(),tail,abs(S[3])
if __name__=="__main__":
    for T in(28,32,36,37,38,40,44,49,64):
        t0=time.time();lo=None
        for d in(0,1e-4,3e-4,1e-3,.003,.01,.02,.04,.06,.08,.1,.12,.16,.2,.21,.22,.23,.24):
            s=solve(T,d)
            if s is None or s[0]>=0 or s[1]<=0 or not s[2] or s[3]>1e-12: 
                if d==0: print("   fail detail",s)
                break
            lo=(d,s[0],s[1])
        print("|t|max=%d: "%T+("no certificate found" if lo is None else "verified certificate up to delta=%g (max over c3 of sum %.1e, min F %.1e)"%lo),"%.0fs"%(time.time()-t0),flush=True)
