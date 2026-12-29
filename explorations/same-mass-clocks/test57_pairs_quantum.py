"""P57 Part C, medium 2: small quantum medium, exact diagonalisation. D259, independent tester.
Two mirror-image layers, each a square of four spins 1/2 plus one centre qubit (10 qubits, 1024 states).
h_0x=X_s, h_0y=Z_s (they do not commute), h_00=Z_c. All real, so real for the reflection.
Layer: -a sum_nn(XX+ZZ) - b sum_nn YY - d sum_diag(XX+ZZ) - f Z_c sum_nn(XX+ZZ) - Gamma X_c - e Z_c.
Between layers: -k1 sum(XX'+ZZ') + k2 sum YY' - k3 Z_cZ_c' - k4 sum (Z_cX)(Z_c'X')+(Z_cZ)(Z_c'Z') - k5 X_cX_c', k>=0
(reflection positive: Theta(Y)=Y*=-Y). The full matrix is diagonalised; reflection positivity is not used.
usage: test57_pairs_quantum.py [seed] [nsets] [nomix]   nomix sets k4=0, so h_0i never multiplies Z_c between layers"""
import sys,numpy as np
from scipy.linalg import eigvalsh
from functools import reduce
np.set_printoptions(legacy="1.25",precision=4)
seed=int(sys.argv[1]) if len(sys.argv)>1 else 25941; N=int(sys.argv[2]) if len(sys.argv)>2 else 60
rng=np.random.default_rng(seed)
I=np.eye(2);X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);iY=np.array([[0,1],[-1,0.]])   # Y=-i*iY, YY=-iY iY
op=lambda M,s: reduce(np.kron,[M if j==s else I for j in range(5)]); E=np.eye(32)
Xs=[op(X,s) for s in range(4)];Zs=[op(Z,s) for s in range(4)];Ys=[op(iY,s) for s in range(4)];Xc,Zc=op(X,4),op(Z,4)
nn=[(0,1),(1,2),(2,3),(3,0)]; dg=[(0,2),(1,3)]; tan=np.array([(-1,1),(-1,-1),(1,-1),(1,1)])/np.sqrt(2)
circ=sum(tan[s,0]*Xs[s]+tan[s,1]*Zs[s] for s in range(4))
ex=lambda B:sum(Xs[s]@Xs[t]+Zs[s]@Zs[t] for s,t in B); NNx,DGx=ex(nn),ex(dg); NNy=-sum(Ys[s]@Ys[t] for s,t in nn)
kk=np.kron
W=[-sum(kk(A,A) for A in Xs+Zs), -sum(kk(A,A) for A in Ys), -kk(Zc,Zc), -sum(kk(Zc@A,Zc@A) for A in Xs+Zs), -kk(Xc,Xc)]
# W[1]: + YY' = -(iY)(iY')
def model(sign=1.):
    a,b,d,f,G,e=rng.normal(0,[1,1,.6,1.2,1,1.2]); k=rng.choice([.2,1,3],5)*rng.uniform(0,1,5)*(rng.random(5)<.75)
    if 'nomix' in sys.argv: k[3]=0; k[0]=k[0] or 1.
    if k[0]+k[3]==0: k[3]=1.
    return -a*NNx-b*NNy-d*DGx-f*Zc@NNx-G*Xc-e*Zc, sign*sum(q*w for q,w in zip(k,W)),(a,b,d,f,G,e,k)
def F(h,V,A,B,s,t,T):
    HL=h-s*A[0]*circ-A[1]*Zc; HR=h-t*B[0]*circ-B[1]*Zc
    w=eigvalsh(kk(HL,E)+kk(E,HR)+V,overwrite_a=True,check_finite=False); return np.array([w[0],w[0]-T*np.log(np.exp(-(w-w[0])/T).sum())])
def D(h,V,A,B,T):
    pp,mm,pm=F(h,V,A,B,1,1,T),F(h,V,A,B,-1,-1,T),F(h,V,A,B,1,-1,T); return pm-.5*(pp+mm),abs(pp-mm).max()
body=lambda:(10**rng.uniform(-1,1.),10**rng.uniform(-1.,1.))
def run(sign,N,full=True):
    L=[];Un=[];R=[];sy=0;best=None
    for _ in range(N):
        h,V,par=model(sign);A,B=body(),body();T=10**rng.uniform(-1,.7)
        d,e=D(h,V,A,A,T);L.append(d);sy=max(sy,e)
        if full:
            sm=(A[0]*.02,A[1]);ds,_=D(h,V,sm,sm,T);R.append(np.where(ds>1e-10,d/np.where(ds==0,1,ds)/2500,np.nan))
            f,_=D(h,V,A,B,T);Un.append(f)
            if best is None or f[0]<best[0][0]: best=(f,A,B,T,par)
    return np.array(L),np.array(Un),np.array(R),sy,best
if __name__=='__main__':
    L,Un,R,sy,best=run(1.,N); tol=1e-9
    for j,nm in enumerate(('ground state','thermal')):
        l,u,r=L[:,j],Un[:,j],R[:,j];ok=r==r
        print(f'seed {seed} {nm}: LIKE {N}, min D {l.min():.2e}, violations<-1e-9: {(l<-tol).sum()}, D>1e-9: {(l>tol).sum()}, max {l.max():.3g}; below half linear {(r[ok]<.5).sum()}/{ok.sum()}, above twice {(r[ok]>2).sum()}; UNLIKE Einstein sign {(u<-tol).sum()}/{N}, min {u.min():.3g}')
    print('F(++)-F(--)',f'{sy:.1e}','best unlike (D ground,thermal; A; B; T; a b d f G e k):',best)
    L,*_=run(-1.,12,False);print('CONTROL, interlayer sign reversed: like violations',(L<-tol).sum(0),'of 12, min',L.min(0))
