# nonlinear hairy branch on smooth n=1 (or other n): seed from zero mode, then march
import numpy as np, sys, time, os
VERB='VERB' in os.environ
from sol2 import *
def rep(P,a,q2,u,ok,tag=''):
    d,qa=P.diagx(u); w=np.append(P.w,1.); D=d[2:-1]; i,j=np.unravel_index(D[...,1].argmax(),D[...,1].shape)
    print('%s a=%.4f q/qW=%.4f ok=%s xi2=%.1e Kmax=%.6g (s=%.2f w=%.3f) K_IR=%.6g F2max=%.5g phimax=%.5f phiIRax=%.5f N,M_IRax=%.4f,%.4f'%(tag,a,np.sqrt(q2)/P.D,ok,np.abs(D[:,:-1,0]).max(),D[...,1].max(),P.s[i+2],w[j],D[-1,:,1].max(),-D[...,2].min(),np.abs(D[...,4]).max(),abs(d[-2,-1,4]),np.sqrt(abs(qa[-2,0,0])),np.sqrt(abs(qa[-2,1,0]))),flush=True)
def seed(P,a,avals,size=.15):
    u=P.vac()
    for x in avals+[a]: u,ok=P.newton(u,x,0.,hair=False,tol=1e-8)
    e,V=P.scalar_eig(u,k=2,irb='N' if P.ir=='N' else 'D'); i=np.argsort(e.real)[0]; q2=e.real[i]
    assert ok
    print('onset q/qW at a=%g: %.5f'%(a,np.sqrt(q2)/P.D),flush=True)
    t=np.zeros_like(u); t[...,6]=V; m=np.abs(V*P.w**P.D).max(); t/=m; N=u.size/7; nn=np.sqrt((t**2).sum()/N)
    T=((t/nn).reshape(-1),0.)
    for sz in (size,size/2,size/4):
        u1,_,q21,ok=P.arcstep(u,a,q2,T,sz*nn,'q2',True,tol=1e-8,itmax=14)
        if ok: break
    rep(P,a,q21,u1,ok,'seed'); return u1,q21,ok
def march(P,u,a,q2,path,tag,minstep=1e-3,tmax=1e9,save=None):
    """path: list of (a,qq) targets; adaptive substeps with linear extrapolation"""
    t0=time.time(); prev=None
    for (at,qt) in path:
        f=0.; a0,q0=a,np.sqrt(q2)/P.D; st=1.; 
        while f<1-1e-12:
            st=min(st,1-f); a1=a0+(f+st)*(at-a0); qq=q0+(f+st)*(qt-q0)
            g=u
            if prev is not None:
                pa,pq,pu=prev; den=(a-pa)**2+(np.sqrt(q2)/P.D-pq)**2; num=(a1-a)*(a-pa)+(qq-np.sqrt(q2)/P.D)*(np.sqrt(q2)/P.D-pq)
                if den>0 and abs(num/den)<3: g=u+num/den*(u-pu)
            un,ok=P.newton(g,a1,(qq*P.D)**2,tol=1e-6,itmax=9,verb=VERB)
            ok=ok and np.abs(un[...,6]).max()>1e-6
            if ok:
                P.setref(un); prev=(a,np.sqrt(q2)/P.D,u); u,a,q2=un,a1,(qq*P.D)**2; f+=st; st*=1.5
            else:
                st/=2
                if st*max(abs(at-a0),abs(qt-q0))<minstep: print(tag,'STUCK at a=%.4f q=%.4f'%(a,np.sqrt(q2)/P.D),flush=True); return u,a,q2,False
            if time.time()-t0>tmax: print('time'); return u,a,q2,False
        rep(P,a,q2,u,True,tag)
        if save: np.savez(save%(a,np.sqrt(q2)/P.D),u=u,a=a,q2=q2,par=[P.n,P.nw,P.ns,P.s[0],P.s[-1],P.D],kap=P.kap,sc=np.nan if P.sc is None else P.sc,L=P.L)
    return u,a,q2,True
def regrid(Pold,u,Pnew):
    from scipy.interpolate import make_interp_spline
    X=2*Pold.x-1; V=np.polynomial.chebyshev.chebvander(X,Pold.nw-1); w=Pnew.w
    xo=w if Pold.kap==0 else 1-np.arcsinh((1-w)*np.sinh(Pold.kap))/Pold.kap
    c=np.linalg.solve(V,u.transpose(1,0,2).reshape(Pold.nw,-1)); v=(np.polynomial.chebyshev.chebvander(2*xo-1,Pold.nw-1)@c).reshape(Pnew.nw,Pold.ns,7).transpose(1,0,2)
    s=np.clip(Pnew.s,Pold.s[0],Pold.s[-1]); r=make_interp_spline(Pold.s,v,k=5)(s)
    lo=Pnew.s<Pold.s[0]; 
    if lo.any(): r[lo,:,5]*=np.exp(Pnew.s[lo]-Pold.s[0])[:,None]; r[lo,:,6]*=np.exp(Pnew.D*(Pnew.s[lo]-Pold.s[0]))[:,None]
    r[:,0,:5]=[1,1,0,1,1]; return r
def load(f):
    z=np.load(f); p=z['par']; k=float(z['kap']) if 'kap' in z else 0.
    sc=None if ('sc' not in z or np.isnan(z['sc'])) else float(z['sc']); L=float(z['L']) if 'L' in z else 2.
    P=Prob(sc=sc,L=L,nw=int(p[1]),ns=int(p[2]),s0=p[3],s1=p[4],n=p[0],Dl=p[5],kap=k,ir='N' if p[0]==1 else 'D'); return P,z['u'],float(z['a']),float(z['q2'])
