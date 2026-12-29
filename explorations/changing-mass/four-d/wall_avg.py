"""Averaged frozen rule at a wall at rest (mu=1 for x<0, 2 for x>0), D=4, no sprinkling.
Transform over the two directions along the wall (q). Then k depends on s0=sqrt(t^2-x^2) only:
 M(s0;q)=2 pi int_0^{s0} s J0(q sqrt(s0^2-s^2)) k(s) ds.   phi_side = K_side*J - (mu_other-mu_side) K_side*(phi on the other side).
usage: wall_avg.py Ml Tmax h mode   mode=blur (all q, detector table) or q0 (q=0 only, sizes against time)"""
import numpy as np, sys
from avg import *
from scipy.special import j0
def Mtab(K,i,q,S0):
    """M on the grid S0; i=None: exact kernel is not needed here"""
    x,w=gl(200); y=(x+1)*np.pi/4; ww=w*np.pi/4; a=np.sqrt(K.rho)/(2*np.pi*np.sqrt(6)); out=np.zeros(len(S0))
    S=np.outer(S0,np.sin(y)); R=np.outer(S0,np.cos(y)); out=-2*np.pi*((K.sp[i](S)*S*R*j0(q*R))@ww)
    for n,s0 in enumerate(S0):
        if s0<=0: continue
        th=np.arcsin(min(1,3.4*K.ell/s0)); y1=(x+1)*th/2; s=s0*np.sin(y1); r=s0*np.cos(y1)
        out[n]+=2*np.pi*np.sum(w*th/2*a*np.exp(-C*K.rho*s**4)*s*r*j0(q*r))
    return out
def solve(ell,T,h,q,K,S=1.,R=2.,wall=True):
    nt=int(round((T+2*S)/h))+1; L=T+2*S+R+1; n=int(round(L/h)); X=(np.arange(-n,n)+.5)*h; nf=2*len(X)
    s=np.linspace(0,T+2*S+.1,2500); Mt=[CubicSpline(s,Mtab(K,i,q,s)) for i in (0,1)]
    lag=np.arange(nt)*h; xx=np.arange(-len(X),len(X))*h
    # cell-averaged in t and x (3x3 sub-points) to soften the light-cone edge
    kh=[np.zeros((nt,nf//2+1),complex) for _ in (0,1)]
    sub=(np.arange(4)+.5)/4-.5
    for i in (0,1):
        for l in range(nt):
            v=np.zeros(nf)
            for a1 in sub:
                for b1 in sub:
                    tt=lag[l]+a1*h
                    if tt<=0: continue
                    z=tt*tt-(xx+b1*h)**2; v+=np.where(z>0,Mt[i](np.sqrt(np.maximum(z,0))),0)/16
            kh[i][l]=np.fft.rfft(np.fft.ifftshift(v))
    pg,pw=gl(80); p=(pg+1)*R/2; pw=pw*R/2; nb=1/(4*np.pi*R**3*8/105); r2=p[:,None]**2+X[None]**2
    b=nb*np.where(r2<R*R,(1-r2/R/R)**2,0); bq=(2*np.pi*p*pw*j0(q*p))@b
    J=lambda t: 15/16/S*(1-(t/S)**2)**2 if abs(t)<S else 0.
    t=-S+np.arange(nt)*h; ph=np.zeros((nt,len(X))); right=X>0; mu=(1.,2.) if wall else (1.,1.)
    pr=np.zeros((nt,nf//2+1),complex); pl=pr.copy(); bh=np.fft.rfft(bq,nf); Jt=np.array([J(x) for x in t]); dv=h*h
    for i in range(nt):
        # history j<=i-1 plus same-step lag 0 cell for the source only (kernel ~0 there)
        A=(Jt[:i+1,None]*kh[0][i::-1][:i+1]).sum(0)*bh; B=(Jt[:i+1,None]*kh[1][i::-1][:i+1]).sum(0)*bh
        if i:
            A-=(mu[1]-mu[0])*np.einsum('ij,ij->j',kh[0][i:0:-1],pr[:i]); B+=(mu[1]-mu[0])*np.einsum('ij,ij->j',kh[1][i:0:-1],pl[:i])
        a=np.fft.irfft(A,nf)[:len(X)]*dv; bb=np.fft.irfft(B,nf)[:len(X)]*dv
        ph[i]=np.where(right,bb,a) if wall else a
        pr[i]=np.fft.rfft(np.where(right,ph[i],0),nf); pl[i]=np.fft.rfft(np.where(right,0,ph[i]),nf)
    return t,X,ph,bq,Jt
if __name__=="__main__":
    ell,T,h=map(float,sys.argv[1:4]); mode=sys.argv[4]; K=Kernels(ell,T+2.2,[1.,2.])
    if mode=='q0':
        t,X,ph,bq,_=solve(ell,T,h,0.,K); print("# Ml=%g h=%g q=0:  T  max|phi| over x in the window (T-3,T)"%(ell,h))
        for a in np.arange(6,T+.1,3): w=(t>a-3)&(t<=a); print("%5.1f %.5g"%(a,np.abs(ph[w]).max()))
    else:
        x,w=gl(20); qs=(x+1)*2.5; w=w*2.5; Td=np.arange(2,T+.01,1.); out=np.zeros(len(Td))
        for q,wi in zip(qs,w):
            t,X,ph,bq,_=solve(ell,T,h,q,K)
            for n,a in enumerate(Td):
                ww=np.where(np.abs(t-a)<1,15/16*(1-(t-a)**2)**2,0)*h; out[n]+=wi*q/(2*np.pi)*np.sum(ww[:,None]*ph*bq[None])*h
        print("# averaged frozen rule at the wall, blurred, Ml=%g h=%g"%(ell,h))
        for a,o in zip(Td,out): print("%5.1f %+.6f"%(a,o))
