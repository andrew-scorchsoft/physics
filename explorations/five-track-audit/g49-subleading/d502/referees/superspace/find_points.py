from crit import *
import time
k=2
t0=time.time(); V,G,J,S=build(k,True,True); print(len(V),time.time()-t0,flush=True)
rng=np.random.default_rng(0); z=np.array([.3+.2j,.7,-.4+.1j])
G(rng.normal(size=len(V)),z);print(time.time()-t0,flush=True)
pts=[]
for t in range(30):
    x,r=solve(G,J,len(V),z,rng,it=600); f=unpack(x,k,True,True)
    D=[f['D',0,0],f['D',0,1],f['D',1,1]]
    det=np.trace(D[0]@(D[1]@D[2]-D[2]@D[1]))
    sv=np.linalg.svd(np.array([d.ravel() for d in D]))[1]
    X=[f['X',A,C] for A in range(4) for C in range(A+1,4)]
    cc=max(abs(a@b-b@a).max() for a in X for b in X); dc=max(abs(a@b-b@a).max() for a in X for b in D)
    print(t,'%.1e'%r,'max %.1f'%abs(x).max(),'S=%s'%np.round(S(x,z),6),'DDD',np.round(det,8),'sv',np.round(sv,5),'[X,X]%.2e [X,D]%.2e'%(cc,dc),flush=True)
    if r<1e-11: pts.append(x)
import pickle; pickle.dump((z,pts),open('pts_k2.pkl','wb'))
