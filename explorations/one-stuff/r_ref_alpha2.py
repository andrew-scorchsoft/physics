"""Referee check: alpha_2 against carrier speed in settled media, k=1, tensor speed 1, exchange X as in R-FLOOR.
Fields: scalar phi (speed u, sources rho and T_ii) and nine-component momentum field A_ij (from r_floor_medium.py).
New: optional mixing of phi with the trace of A. Prints alpha_2 = 2(coefficient of w^2 rho^2 + 1/2) and extra power."""
import sys; sys.dont_write_bytecode=True
import numpy as np
from scipy.linalg import eigh
from r_floor_medium import medium,stress,orbit
def sysm(u,aa,b,x,kap,g=1.,V=None):
    as_=2*g*aa/(aa-g); V2=1/as_; Va,Vt=V or (1e3,1e3)
    Kin,V9=medium(as_,aa,b,V2,Va,Vt); Ki=np.zeros((10,10)); P=np.zeros((10,10))
    Ki[:9,:9]=np.linalg.inv(Kin); P[:9,:9]=V9; Ki[9,9]=1/u**2; P[9,9]=1
    for q in (0,4): P[9,q]=P[q,9]=-kap
    return Ki,P
def vec(rho,T,x): return np.r_[T.reshape(9),rho+x*np.trace(T)]
def X(m,x,w,J):
    Ki,P=m; t=vec(J[0],stress(*J,w),x); return t@np.linalg.solve(P-w*w*Ki,t)/2
def obs(m,x,w=1e-3):
    rr=X(m,x,w,(1,0,0,0)); tt=X(m,x,w,(0,1,0,0)); rt=X(m,x,w,(1,1,0,0))-rr-tt
    return rr,2*((rr-.5)/w**2+.5),rt,X(m,x,w,(0,0,0,1)),tt
def power(m,x,e):
    Ki,P=m; lam,a=eigh(P,Ki); w,dvv,dnn,dB=orbit(e,400); dT=dvv-dnn; tot=E=0
    xs,ws=np.polynomial.legendre.leggauss(6)
    for c,wx in zip(xs,ws):
        for p in np.arange(8)*np.pi/4:
            s=np.sqrt(1-c*c); n=np.array([s*np.cos(p),s*np.sin(p),c]); e1=np.array([-np.sin(p),np.cos(p),0])
            R=np.array([e1,np.cross(n,e1),n]); t=np.einsum('ai,bj,ijt->abt',R,R,dT); g=wx/16
            for q in range(10):
                if lam[q]>1e-2:
                    A=a[:9,q]@t.reshape(9,-1)+a[9,q]*(t[2,2]/lam[q]+x*np.einsum('iit->t',t)); tot+=g*np.sum(w*A**2)/(2*lam[q]**1.5)
            E+=g*np.sum(w*(.5*(t[0,0]-t[1,1])**2+2*t[0,1]**2))
    return tot/E-1
if __name__=='__main__':
    # columns: rho rho, alpha2, rho tau, momentum, tau tau
    print('symmetric momentum field, no mixing (alpha2 >= 1/u^2):')
    for u in (1,4,30):
        for b in (0,1,1e6): m=sysm(u,1e6,b,1,0); print(u,b,np.round(obs(m,1),5))
    print('random positive media, potential and kinetic mixing of phi with tr A; x chosen so rho-tau=2')
    rng=np.random.default_rng(3); lo=9; n=0; lo1=9; lo2=9; w=1e-3
    while n<4000:
        u=10**rng.uniform(-.3,1.5); b=10**rng.uniform(-3,3); V=tuple(10**rng.uniform(-1,2,2)); kap=rng.normal()*.4
        Ki,P=sysm(u,1e6,b,0,kap,V=V)
        Kin=np.zeros((10,10)); Kin[:9,:9]=np.linalg.inv(Ki[:9,:9]); Kin[9,9]=u*u        # momentum-space kinetic matrix
        d=rng.uniform(-1,1)*np.sqrt(3*b)*u/np.sqrt(3)*.99                              # couples pi_phi to pi_ii, stays positive
        for q in (0,4,8): Kin[q,9]=Kin[9,q]=d
        if np.linalg.eigvalsh(Kin)[0]<=0 or np.linalg.eigvalsh(P)[0]<-1e-9: continue
        Ki=np.linalg.inv(Kin); s0=np.linalg.pinv(P)[9,9]                               # static phi response, rescale phi charge g
        # charges: phi couples to g rho + g x T_ii ; g^2 s0 =1
        g=s0**-.5; D=np.ones(10); D[9]=1/g; Ki=Ki*np.outer(D,D); P=P*np.outer(D,D)      # absorb g
        f=lambda x: obs((Ki,P),x)[2]; f0=f(0.); x=(2-f0)/(f(1.)-f0); o=obs((Ki,P),x)
        n+=1; lo=min(lo,o[1]); q=1/(u*g)**2*1.0
        t=vec(1,np.zeros((3,3)),0); phi=np.linalg.pinv(P)[9,9]
        lo1=min(lo1,o[1]-phi**2*g**-2/u**2) if abs(d)<1e9 else lo1
    print('least alpha2 over',n,'media: %.3e ; least alpha2-(phi_static/u)^2: %.3e'%(lo,lo1))
