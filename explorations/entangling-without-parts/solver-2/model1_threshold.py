"""Does the full dynamical plaquette (quantum loop, ALL links dephased at rate gamma) reproduce the slaved-field threshold?
Slaved prediction: each lab's field difference is a dipole on its own vertical link minus its loop part: cos(theta)=1/3, gamma*/g2=1/sqrt8=0.3536.
Sudden start adds ringing of the loop: hand prediction for K>>g2: gamma*/g2 = sqrt(4/48)=0.2887.  Matter static, so evolve each (ab,a'b') block."""
import numpy as np, sys
from scipy.linalg import expm
from multiprocessing import Pool
from common import neg
def fields(n,a,b): return np.array([n,1-n,1-a-n,n-1+b],float)
def traces(K,gam,ts,adiab,M):
    ns=np.arange(-M,M+2);d=len(ns);T=np.eye(d,k=1)+np.eye(d,k=-1);dt=ts[1]-ts[0]
    st=[(a,b) for a in(0,1) for b in(0,1)]
    H=[np.diag(.5*sum(fields(ns,a,b)**2))-K/2*T for a,b in st]
    avg=np.linalg.eigh(sum(H)/4)[1][:,0]
    gs=[np.linalg.eigh(h)[1][:,0] for h in H];gs=[g*np.sign(g.sum()) for g in gs]
    F=np.zeros((len(ts),4,4),complex)
    for i in range(4):
        for j in range(i,4):
            D=((fields(ns,*st[i])[:,:,None]-fields(ns,*st[j])[:,None,:])**2).sum(0)
            # rho' = -i(Hi r - r Hj) - gam/2 D*r : split step (Strang), small step
            m=max(20,int(dt*K*4));h=dt/m;Ui=expm(-1j*h*H[i]);Uj=expm(1j*h*H[j]);S=np.exp(-gam/2*h*D);Sh=np.sqrt(S)
            r=np.outer(gs[i] if adiab else avg,gs[j] if adiab else avg).astype(complex)
            for k in range(len(ts)):
                if k:
                    for _ in range(m): r=Sh*(Ui@(Sh*r)@Uj)
                F[k,i,j]=np.trace(r);F[k,j,i]=np.conj(F[k,i,j])
    return F/4
def one(args):
    K,ad=args;M=5 if K<30 else 6;ts=np.linspace(0,8,17);lo,hi=0.,1.
    for _ in range(9):
        g=(lo+hi)/2;F=traces(K,g,ts,ad,M)
        if max(neg(f,2,2) for f in F[8:])>1e-9: lo=g      # late times t>=4
        else: hi=g
    return K,ad,(lo+hi)/2
if __name__=="__main__":
    with Pool(4) as p:
        for K,ad,g in p.map(one,[(K,ad) for K in (1,4,16,40) for ad in (False,True)],chunksize=1):
            print("K/g2=%g  %s start: threshold gamma*/g2 for late-time entanglement = %.3f"%(K,"dressed (adiabatic)" if ad else "sudden",g),flush=True)
