from shoot import *
import time,pickle
def scalar_right(R):
    def g(y,e):
        r,w,s,p,b,E,k=y
        return np.array([p*r+6*w*s, r/R-1])
    return g
import os
GR=float(os.environ.get("GRADE","0"))
def mesh(n):
    s=np.linspace(0,1,n+1)
    if GR==0: return s
    g=lambda s:(np.exp(GR*np.minimum(s,.5)*2)-1)/(np.exp(GR)-1)*.5/GR+np.maximum(s-.5,0)*1.0  # exponential to s=.5 then uniform, C1
    return g(s)/g(np.array(1.))
def guess(psi0,e,R,n,lo=1.0,hi=3.0):
    b=find(psi0,lo,hi,e,L=60,rmax=R);s,ev=shoot(psi0,b,e,dense=True,L=60,rmax=R)
    t0=s.t[-1];
    y=s.y[:,-1];
    # integrate tail as pure AdS-ish: from crossing continue with psi zeroed
    ic=y.copy();
    r=s.y[0]
    # cut where |psi| minimal reliable
    cut=np.argmax(np.abs(s.y[2])<1e-5*psi0) if (np.abs(s.y[2])<1e-5*psi0).any() else len(s.t)-1
    ic=s.y[:,cut].copy();ic[2]=ic[3]=0;tc=s.t[cut]
    s2=solve_ivp(lambda t,y:rhs(y[:,None],e)[:,0],(tc,tc+80),ic,rtol=1e-10,atol=1e-13,events=[ (lambda f:(setattr(f,'terminal',True),f)[1])(lambda t,y:y[0]-R)],dense_output=True)
    T=s2.t[-1];t=mesh(n)*T
    Y=np.array([s.sol(max(q,1e-3)) if q<tc else s2.sol(q) for q in t]).T
    far=t>=tc
    Y[2,far]=ic[2]+s.y[2,cut]*(ic[0]/Y[0,far])**6;Y[3,far]=-6*Y[2,far]*Y[1,far]/Y[0,far]
    Y[:,0]=[0,1,psi0,0,b,0,0]
    return np.concatenate([Y.T.ravel(),[T,e]])
class Cont:
    """family at fixed e. arclength metric on (psi0,ln-ish L,b0, Q)"""
    def __init__(S,e,R=60.,n=1200):
        S.e=e;S.R=R;S.n=n;S.P=BVP(mesh(n),scalar_right(R));S.nx=7*(n+1)+2
        S.wt=np.zeros(S.nx);S.wt[2]=1;S.wt[4]=.3;S.wt[-2]=.02
    def ec(S):
        q=np.zeros(S.nx);q[-1]=1;return q
    def tangent(S,X,prev=None,p0=None):
        F,J=S.P.res(X,True)
        G=np.vstack([S.ec(),S.wt*prev if prev is not None else p0])
        A=sp.vstack([J,sp.csr_matrix(G)]).tocsc();r=np.zeros(S.nx);r[-1]=1
        t=sl.splu(A,permc_spec="NATURAL").solve(r);return t/np.sqrt((S.wt*t*t).sum())
    def step(S,X,t,ds,**k):
        X0=X+ds*t
        def ex(Z): return [Z[-1]-S.e,(S.wt*t*(Z-X0)).sum()],np.vstack([S.ec(),S.wt*t])
        return S.P.solve(X0,ex,**k)
    def fixpsi(S,X,psi0,**k):
        q=np.zeros(S.nx);q[2]=1
        return S.P.solve(X,lambda Z:([Z[-1]-S.e,Z[2]-psi0],np.vstack([S.ec(),q])),**k)
    def obs(S,X):
        Y,L,e=S.P.split(X);Om,Q,M=globals_(Y,e);i=1+np.argmin(Y[1,1:-1]);
        lnh=np.log(Y[1,-1]) # sigma_inf=1 => h(R)=w
        k=Y[6];I=(np.diff(S.P.s)*L*(k[1:]+k[:-1])/2).sum()
        return dict(psi0=Y[2,0],b0=Y[4,0],Om=Om,QN=Q,M=M,Nmin=Y[1,i]**2,rmin=Y[0,i],lnh0=lnh-I,L=L,nod=int((np.diff(np.sign(Y[2]))!=0).sum()),wmin=Y[1].min())
