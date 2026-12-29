"""P57 Part A2 cross-check: the noise covariance by plain single-site Metropolis on a checkerboard (no Fourier
acceleration, no trajectories). D259, independent tester. usage: test57_metropolis.py SEED SECONDS OUT"""
import sys,time,numpy as np
from scipy import fft as sf
c,mus,a,lam,eta=1.3,0.7,0.2,.5,.4; L=12; V=L**3; stiff=(c,mus,mus,mus); ax=(-3,-2,-1)
seed,secs,out=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3]
rng=np.random.default_rng(seed); n=16; x=np.zeros((4,n,L,L,L))
par=np.indices((L,)*3).sum(0)%2; W=np.array([1.9,2.3,2.3,2.3])*.62; rec=[]; acc=[]; t0=time.time(); it=0
def nb(f): return [np.roll(f,s,d) for d in ax for s in (1,-1)]
while time.time()-t0<secs:
    N=[nb(f) for f in x]
    for p in (0,1):
        N=[nb(f) for f in x]; mask=par==p
        D2=[[ (x[i]-q)**2 for q in N[i]] for i in range(4)]
        for hit in range(2):
            for i in range(4):
                new=x[i]+W[i]*rng.uniform(-1,1,x[i].shape); dE=0; nd=[]
                for l in range(6):
                    q=(new-N[i][l])**2; o=D2[i][l]
                    w=(D2[1][l]+D2[2][l]+D2[3][l]) if i==0 else D2[0][l]
                    dE=dE+.5*stiff[i]*(q-o)+.25*lam*(q*q-o*o)+.5*eta*w*(q-o); nd.append(q)
                ok=(rng.random(dE.shape)<np.exp(-np.clip(dE,-50,700)))&mask
                acc.append(2*ok.mean()); x[i]=np.where(ok,new,x[i])
                for l in range(6): D2[i][l]=np.where(ok,nd[l],D2[i][l])
    it+=1
    if it>200 and it%5==0:
        C=sf.irfftn(abs(sf.rfftn(x[0],axes=ax))**2,s=(L,)*3,axes=ax)/V
        C-=C.mean(ax,keepdims=True); rec.append(C.astype('f4'))
rec=np.array(rec)
f=np.minimum(np.arange(L),L-np.arange(L)); q=np.sort(np.stack(np.meshgrid(f,f,f,indexing='ij'),-1).reshape(-1,3),1)[:,::-1]
cl,inv=np.unique(q@[100,10,1],return_inverse=True); r=rec.reshape(-1,V)
o=np.stack([r[:,inv==j].mean(1) for j in range(len(cl))],1).reshape(rec.shape[:2]+(-1,))
np.savez(out,rec=o,cl=cl); print('metropolis seed',seed,'sweeps',it,'x',n,'accept',round(np.mean(acc),3),'time',round(time.time()-t0))
