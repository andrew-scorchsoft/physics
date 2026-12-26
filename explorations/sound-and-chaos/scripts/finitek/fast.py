import os;os.environ['OMP_NUM_THREADS']='1'
import numpy as np,sys,time
from fk import BG
def fdet(b,ks,every=4):
    ks=np.asarray(ks,float);Om=np.stack([b.omega(k) for k in ks]);Om=Om/2;O2=Om@Om;I=np.eye(6)
    ev=I+O2/10;od=Om/2+Om@O2/120;P=ev+od;M=ev-od
    im=b.im;Ef=np.linalg.solve(M[:,:im],P[:,:im]);Eb=np.linalg.solve(P[:,im:],M[:,im:]);Ef=Ef@Ef;Eb=Eb@Eb
    X,H=map(np.array,zip(*[b.start(k) for k in ks]))
    def orth(X):
        Q,R=np.linalg.qr(X);return Q*np.sign(np.einsum('kii->ki',R))[:,None,:]
    def chain(E,X,rng):
        for j,i in enumerate(rng):
            X=E[:,i]@X
            if j%every==0:X=orth(X)
        return orth(X)
    X=chain(Ef,X,range(im));H=chain(Eb,H,range(Eb.shape[1]-1,-1,-1))
    return np.linalg.det(np.concatenate([X,H],-1))
if __name__=='__main__':
    from spl import build
    from prof import thermo
    from cma import cma
    p=np.load('spl_1.0_7.0.npy');F,_=build(p,1.,7.,9);ks=np.array([0,.4,1,2.4,10,200,5000])
    for N1,N2 in((700,200),(1500,400),(3500,700)):
        t=time.time();b=BG(F,-14.,8001);b.setup(N1=N1,N2=N2,tauh=11);print(N1,np.round(fdet(b,ks),4),time.time()-t)
