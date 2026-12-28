"""Q0529: kinetic (velocity) form of L = R4 - S_mn S^mn + S^2 , S_mn = nabla_(m N_n) - (1/2)d_y g (no velocities squared changes)
velocities: k_ij (6), V = velocity of timelike shift phi, v_i (3). check det/signature on random points"""
import numpy as np, itertools
rng=np.random.default_rng(0); pairs=[(i,j) for i in range(3) for j in range(i,3)]
def L(x,phi,a,lam=1,mu=1):
    k=np.zeros((3,3)); 
    for (i,j),y in zip(pairs,x[:6]): k[i,j]=k[j,i]=y
    V=x[6]; v=x[7:]
    Snn=-V; Sni=.5*(v-2*k@a); Sij=phi*k; S=-Snn+np.trace(Sij)
    return np.sum(k*k)-np.trace(k)**2-lam*(Snn**2-2*Sni@Sni+np.sum(Sij*Sij))+mu*S**2
def H(phi,a,**kw):
    n=10; M=np.zeros((n,n)); I=np.eye(n)
    for i in range(n):
        for j in range(n): M[i,j]=.5*(L(I[i]+I[j],phi,a,**kw)-L(I[i],phi,a,**kw)-L(I[j],phi,a,**kw))
    return M
for phi,a in [(0,np.zeros(3)),(0,rng.normal(size=3)*.3),(1e-2,np.zeros(3)),(.3,rng.normal(size=3)*.3),(-.7,rng.normal(size=3)),(1.3,rng.normal(size=3))]:
    w=np.linalg.eigvalsh(H(phi,a)); print('phi',phi,'zero',(abs(w)<1e-12).sum(),'neg',(w<-1e-12).sum(),'pos',(w>1e-12).sum(),'smallest |eig| %.2e'%abs(w).min())
print('lam!=mu:',[((abs(w)<1e-12).sum(),(w<-1e-12).sum()) for w in [np.linalg.eigvalsh(H(0,np.zeros(3),lam=1,mu=m)) for m in (.9,1.1)]])
