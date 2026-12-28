"""Small checks for readings (C), (C-weak) and (D)."""
import numpy as np
rng=np.random.default_rng(0); dag=lambda a:a.conj().T
eta=np.diag([-1.,1,1,1])
print("1. graviton kernel is positive on conserved T at null q (T_mn T^mn* - |T|^2/2 = |Txx-Tyy|^2/2+2|Txy|^2)")
w=[]
for _ in range(2000):
    n=rng.normal(size=3);n/=np.linalg.norm(n); q=np.r_[1,n]           # upper index
    S=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));S=(S+S.T)/2     # T^ij free; conservation gives the rest
    T=np.zeros((4,4),complex);T[1:,1:]=S;T[0,1:]=T[1:,0]=S@n;T[0,0]=n@S@n
    assert np.allclose(T@eta@q,0)
    val=np.einsum('ab,cd,ac,bd',T,T.conj(),eta,eta).real-abs(np.trace(T@eta))**2/2
    e1=np.linalg.svd(n[None])[2][1:]; P=e1@S@e1.T
    assert np.isclose(val,abs(P[0,0]-P[1,1])**2/2+2*abs(P[0,1])**2); w.append(val)
print("   min over 2000 samples:",min(w))

print("2. joint noise without single-species noise breaks positivity: least eigenvalue of [[0,c],[c,0]] c=.1:",np.linalg.eigvalsh([[0,.1],[.1,0]])[0])
print("   glow e1,e2 allows joint noise up to sqrt(e1 e2), saturated: eig",np.linalg.eigvalsh([[1e-4,np.sqrt(1e-4*4e-2)],[np.sqrt(1e-4*4e-2),4e-2]]))

print("3. contact kick V=A x B with A,B lowering: dark on every product of ground states, yet averages move")
sm=np.array([[0,1],[0,0]],complex);I=np.eye(2);V=np.kron(sm,sm);n1=np.kron(np.diag([0,1]),I)
D=lambda r:V@r@dag(V)-(dag(V)@V@r+r@dag(V)@V)/2
ket=lambda a,b:np.kron(I[a],I[b])
for a in (0,1):
    for b in (0,1):
        r=np.outer(ket(a,b),ket(a,b)); print("   state",(a,b),"|D|=%.3f"%np.linalg.norm(D(r)),"d<excitation of 1>=%.3f"%np.trace(n1@D(r)).real)
print("   so species 1 decays faster if 2 is excited: a signal unless the kick is local at one point")

print("4. free scalar: trace form factor <p'|T|p>=q^2-2m^2 (zero on the spacelike shell q^2=2m^2)")
m=1.3
for _ in range(3):
    p,k=rng.normal(size=(2,3));P=np.r_[np.sqrt(m*m+p@p),p];K=np.r_[np.sqrt(m*m+k@k),k];q=P-K
    T=np.outer(P,K)+np.outer(K,P)-np.linalg.inv(eta)*(P@eta@K+m*m); print("   ",np.trace(T@eta)-(q@eta@q-2*m*m))

print("5. reading (D): spin-2 share a, spin-0 share 1-a; same static pull, different elsewhere")
Q=np.array([[1,1j,0],[1j,-1,0],[0,0,0]])  # third derivative of quadrupole, circular orbit (rotating)
u=rng.normal(size=(400000,3));u/=np.linalg.norm(u,axis=1)[:,None]
sc=0.25*np.mean(abs(np.einsum('ni,ij,nj->n',u,Q,u))**2); gr=np.sum(abs(Q)**2)/5
print("   scalar power / graviton power for a circular binary = %.4f (1/6=%.4f)"%(sc/gr,1/6))
for a in (1,.5,0): print("   a=%.1f static pull 1.0  light bending/GR %.2f  radiated power/GR %.3f"%(a,a,a+(1-a)/6))
