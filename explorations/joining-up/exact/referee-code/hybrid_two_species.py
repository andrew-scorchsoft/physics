"""Two kinds of matter (one oscillator each) coupled only to one classical oscillator (phi, pi), never to each other.
  dq_i = p_i,  dp_i = -w^2 q_i - lam phi,  dphi = pi,  dpi = -Om^2 phi - lam (q_1 + q_2) + noise of strength sig.
Matter loses coherence as -(1/2) sum G_ij [q_i,[q_j,rho]].  Legal (completely positive) iff  G >= lam^2/(4 sig) * [[1,1],[1,1]].
  A. 'universal, least noise': G = lam^2/(4 sig) [[1,1],[1,1]]      (the field watches the SUM q_1 + q_2)
  B. 'each kind on its own':   G = lam^2/(2 sig) [[1,0],[0,1]]      (no shared loss of coherence)
Everything is Gaussian and exact. Covariances V = <{x,x'}>, vacuum = 1."""
import numpy as np
from scipy.linalg import expm, block_diag
J=np.array([[0,1.],[-1,0]]); O2=block_diag(J,J)
def run(lam,sig,G,w=1.,Om=1.,t=1.,sc=1.,vq=None):
    A=np.zeros((6,6)); A[0,1]=A[2,3]=1; A[1,0]=A[3,2]=-w*w; A[1,4]=A[3,4]=-lam; A[4,5]=1; A[5,4]=-Om**2; A[5,0]=A[5,2]=-lam
    D=np.zeros((6,6)); D[np.ix_([1,3],[1,3])]=2*G; D[5,5]=2*sig
    M=np.block([[-A,D],[np.zeros((6,6)),A.T]])*t; X=expm(M); F=X[6:,6:].T; N=F@X[:6,6:]
    return F,N
mn=lambda M: np.linalg.eigvalsh(M)[0]
P=np.diag([1,1,1,-1.])
def report(F,N,s,sc):
    V0=block_diag(np.diag([1/s,s]),np.diag([1/s,s]),sc*np.eye(2)); V=F@V0@F.T+N; Vq=V[:4,:4]
    leg=mn(V+1j*block_diag(O2,np.zeros((2,2)))) ; ent=mn(P@Vq@P+1j*O2)
    Vc=Vq-V[:4,4:]@np.linalg.pinv(V[4:,4:])@V[4:,:4]; cond=mn(P@Vc@P+1j*O2)
    X=F[:2,2:4]; Y=F[:2,:2]@np.diag([1/s,s])@F[:2,:2].T+F[:2,4:]@(sc*np.eye(2))@F[:2,4:].T+N[:2,:2]
    return leg,ent,cond,mn(Y+1j*J-1j*X@J@X.T),mn(Y+1j*J+1j*X@J@X.T)
if __name__=="__main__":
    one=np.ones((2,2)); I=np.eye(2)
    print("negative = fails. columns: legal? | two species PPT, field forgotten | same, field known | map 2->1: legal | can't entangle a helper")
    for lam,sig,Om,t in ((1.,.5,1.,1.5),(1.,.5,3.,2.),(3.,1.5,3.,3.),(3.,.5,5.,2.)):
        for nm,G in (("A universal",lam**2/(4*sig)*one),("B separate ",lam**2/(2*sig)*I),("A less noise (illegal)",.7*lam**2/(4*sig)*one)):
            F,N=run(lam,sig,G,Om=Om,t=t); print(f" lam={lam} sig={sig} Om={Om} t={t} {nm:24s}"," ".join(f"{x:+.4f}" for x in report(F,N,1.,.0)))
    print("search: most negative PPT value found over random parameters (legal models only)")
    rng=np.random.default_rng(1); best={"A":[9]*4,"B":[9]*4}
    for _ in range(40000):
        lam,sig,Om,w,t=np.exp(rng.uniform(-1.5,1.5,5)); s=np.exp(rng.uniform(-3,3)); sc=rng.choice([0,.1,1])
        for k,G in (("A",lam**2/(4*sig)*one),("B",lam**2/(2*sig)*I)):
            F,N=run(lam,sig,G,w=w,Om=Om,t=t)
            if np.abs(F).max()>1e3: continue
            r=report(F,N,s,sc)
            if r[0]<-1e-6: print("not legal?",k,r[0])
            for i,v in enumerate((r[1],r[2],r[4])):
                if v<best[k][i]: best[k][i]=v
    for k in best: print(k," field forgotten %.4f | field known %.4f | helper test %.4f"%tuple(best[k][:3]))
