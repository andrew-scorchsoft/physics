"""Endless-throat core: regular centre -> AdS2xS2 with psi=0. No exterior. Unknown psi0,b0 at fixed L,e."""
from cont import *
def nh(x,e,al=AL,lam=LAM):
    """exact near horizon RN-AdS: E(=e*field), 1/L2, nu^2"""
    f2=(1/x**2-lam)/al; k2=1/x**2-2*lam; m2=(1-e*e*f2/k2)/k2
    return e*np.sqrt(f2),np.sqrt(k2),m2+.25
def rthroat(e,Y,al=AL,lam=LAM):
    r,E=Y[0],Y[5];q2=al*(r*r*E/e)**2  # q2/x^4=1/x^2-lam -> x^2 = X: -lam X^2+X-q2=0
    return np.sqrt((-1+np.sqrt(1-4*lam*q2))/(-2*lam))
def right_int(al=AL,lam=LAM):
    def g(y,e):
        r,w,s,p,b,E,k=y
        x=np.sqrt((-1+np.sqrt(1-4*lam*al*(r*r*E/e)**2))/(-2*lam))
        f,k2,nu2=nh(x,e,al,lam); 
        nu=np.sqrt(nu2) if np.real(nu2)>0 else 0*nu2
        return np.array([w, p+(.5+nu)*k2*s])
    return g
def cut_guess(C,X,Lint,n):
    """take the part of a deep solution up to min N and extend to length Lint"""
    from scipy.interpolate import CubicHermiteSpline as H
    Y,L,e=C.P.split(X);i=1+np.argmin(Y[1,1:-1]);t=C.P.s*L
    tn=np.linspace(0,Lint,n+1);Z=H(t,Y,rhs(Y,e),axis=1)(np.minimum(tn,t[i]));Z[:,0]=Y[:,0]
    far=tn>t[i];Z[1,far]=0;Z[2,far]*=np.exp(-.6*(tn[far]-t[i]));Z[3,far]*=np.exp(-.6*(tn[far]-t[i]))
    return np.concatenate([Z.T.ravel(),[Lint,e]])
class Int:
    def __init__(S,L,n,al=AL,lam=LAM,pot=1.0):
        S.L=L;S.n=n;S.P=BVP(mesh(n),right_int(al,lam),al=al,lam=lam,pot=pot);S.nx=7*(n+1)+2;S.al=al;S.lam=lam
        S.qL=np.zeros(S.nx);S.qL[-2]=1;S.qe=np.zeros(S.nx);S.qe[-1]=1
        S.wt=np.zeros(S.nx);S.wt[2]=1;S.wt[4]=1;S.wt[-1]=100;S.wt[7*n]=.01
    def at(S,X,e,**k): 
        return S.P.solve(X,lambda Z:([Z[-2]-S.L,Z[-1]-e],np.vstack([S.qL,S.qe])),**k)
    def tangent(S,X,prev=None,p0=None):
        F,J=S.P.res(X,True);G=np.vstack([S.qL,S.wt*prev if prev is not None else p0])
        r=np.zeros(S.nx);r[-1]=1;t=sl.splu(sp.vstack([J,sp.csr_matrix(G)]).tocsc()).solve(r);return t/np.sqrt((S.wt*t*t).sum())
    def step(S,X,t,ds,**k):
        X0=X+ds*t
        return S.P.solve(X0,lambda Z:([Z[-2]-S.L,(S.wt*t*(Z-X0)).sum()],np.vstack([S.qL,S.wt*t])),**k)
    def obs(S,X):
        Y,L,e=S.P.split(X);x=rthroat(e,Y[:,-1],S.al,S.lam);f,k,n2=nh(x,e,S.al,S.lam);j=S.n//2
        return dict(e=e,psi0=Y[2,0],b0=Y[4,0],x=x,rend=Y[0,-1],nu2=n2,nod=int((np.diff(np.sign(Y[2]))!=0).sum()),Emid=Y[5,j],Eex=f,kmid=Y[6,j],kex=k,psimid=Y[2,j],psiend=Y[2,-1],xmid=Y[0,j])
