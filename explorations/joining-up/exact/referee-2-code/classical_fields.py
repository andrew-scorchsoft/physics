"""Second referee. Section 12.
A. Two oscillators watched through their SUM. Exact solution of the moment equations (matrix exponential), plus the state once the field's path is known.
B. The same law as a map from species 2 (with a helper) to species 1: does (i) fail?
C. Jump laws on qubits. The condition must hold for each jump z' -> z, not only for the total loss of coherence.
D. The split of W, on random matrices with exact zero modes, and random laws that pass: the partial transpose, with a helper, history known or not."""
import numpy as np
from scipy.linalg import expm, block_diag
from numpy.linalg import eigvalsh, pinv, norm
rng=np.random.default_rng(5); J2=np.array([[0,1],[-1,0.]])
def symp(V,flip=()):                      # least symplectic value (vacuum 1/2) after flipping the momenta of the listed modes
    n=len(V)//2; P=np.ones(2*n); P[[2*m+1 for m in flip]]=-1; V=P[:,None]*V*P; return np.min(abs(np.linalg.eigvals(1j*np.kron(np.eye(n),J2)@V)))
def law(shared,lam,sig,Om,helper=False,w1=1,w2=1):  # order: q1 p1 q2 p2 (qH pH) Q P
    nq=6 if helper else 4; A=np.zeros((nq+2,nq+2)); D=np.zeros_like(A)
    for i,w in ((0,w1),(2,w2)): A[i,i+1]=1;A[i+1,i]=-w*w;A[i+1,nq]=-lam
    A[nq,nq+1]=1;A[nq+1,nq]=-Om**2;A[nq+1,0]=A[nq+1,2]=-lam
    G=lam**2/(4*sig)*np.ones((2,2)) if shared else lam**2/(2*sig)*np.eye(2); D[np.ix_([1,3],[1,3])]=G; D[-1,-1]=sig; return A,D
def evolve(A,D,V,t):                      # Van Loan: exact
    n=len(A); E=expm(np.block([[-A,D],[np.zeros((n,n)),A.T]])*t); F=E[n:,n:].T; return F@V@F.T+F@E[:n,n:]
print("A. lam=1 sig=.5 Om=1 t=1.5, field forgotten (page: 0.4728 and 0.8722)")
for s in (True,False):
    A,D=law(s,1,.5,1); V=evolve(A,D,np.diag([.5]*4+[0,0]),1.5)[:4,:4]; print("   ","shared" if s else "own   ",f"legal {symp(V):.4f}   after partial transpose {symp(V,(1,)):.4f}")
def known(shared,lam,sig,t,N=20000):      # field's path known: dP noise gives a record of q1+q2 with noise sig/lam^2. Riccati equation.
    A,D=law(shared,lam,sig,1); A=A[:4,:4].copy(); D=D[:4,:4]; C=np.array([[1,0,1,0.]]); V=np.eye(4)/2; h=t/N
    f=lambda V:A@V+V@A.T+D-V@C.T@C@V*lam**2/sig
    for _ in range(N): k1=f(V);k2=f(V+h*k1/2);V=V+h*k2
    return symp(V),symp(V,(1,))
for s in (True,False): print("   ","shared" if s else "own   ","field's whole path known: legal %.4f   after partial transpose %.4f"%known(s,1,.5,1.5))
best=min(((symp(evolve(*law(True,l,sg,Om),np.diag([.5]*4+[0,0]),t)[:4,:4],(1,)),l,sg,Om,t) for l in (.3,1,2) for sg in (.1,.3,1,3) for Om in (.3,1,2) for t in (.5,1,2,4)))
worst=min(symp(evolve(*law(False,l,sg,Om),np.diag([.5]*4+[0,0]),t)[:4,:4],(1,)) for l in (.3,1,2) for sg in (.1,.3,1,3) for Om in (.3,1,2) for t in (.5,1,2,4))
print(f"    scan of 144 settings, field forgotten: least value, shared {best[0]:.4f} at lam,sig,Om,t={best[1:]};  own {worst:.4f}")
print("B. species 2 starts in a squeezed pair with a helper (strength z), species 1 in ITS vacuum. Keep species 1 and the helper only. Settings from helper_search.py")
def helper(shared,z,lam=2.882,sig=1.818,Om=2.819,w1=2.709,w2=2.26,t=3.153):
    ch,sh=np.cosh(2*z)/2,np.sinh(2*z)/2; Z=np.diag([1,-1.]); V=block_diag(np.diag([1/w1,w1])/2,np.block([[ch*np.eye(2),sh*Z],[sh*Z,ch*np.eye(2)]]),np.zeros((2,2)))
    A,D=law(shared,lam,sig,Om,True,w1,w2); V=evolve(A,D,V,t); i=[0,1,4,5]; return round(symp(V[np.ix_(i,i)]),4),round(symp(V[np.ix_(i,i)],(1,)),4)
for s in (True,False): print("   ","shared" if s else "own   ","(legal, after partial transpose) at z = 0.3, 0.8, 1.5, 3:",[helper(s,z) for z in (.3,.8,1.5,3)])
print("C. two qubits from |00>, jump operators a+ on each. Outcome z=1: a1+ + a2+ ; z=2: a1+ - a2+ . Rates 1/2.")
up=np.array([[0,0],[1,0.]]); I=np.eye(2); L=np.kron(up,I); M=np.kron(I,up); Zs=np.kron(np.diag([1,-1.]),I)
def pt(r,d1,d2): return r.reshape(d1,d2,d1,d2).transpose(0,3,2,1).reshape(d1*d2,d1*d2)
v=np.zeros(4);v[0]=1; r0=np.outer(v,v); K1,K2=(L+M)/np.sqrt(2),(L-M)/np.sqrt(2)
rA=lambda K:K@r0@K.T/np.trace(K@r0@K.T); neg=lambda r,d1=2,d2=2:float(eigvalsh(pt(r,d1,d2))[0])
X=rng.normal(size=(4,4)); print("    total loss of coherence has no shared part:",np.allclose(K1@X@K1.T+K2@X@K2.T,L@X@L.T+M@X@M.T))
print("    least eigenvalue of the partial transpose. z known:",round(neg(rA(K1)),4),round(neg(rA(K2)),4)," z forgotten:",round(neg((rA(K1)+rA(K2))/2),4)," z forgotten, but a field-dependent H_1(z) has turned qubit 1 first:",round(neg((rA(K1)+Zs@rA(K2)@Zs)/2),4))
print("D. split of W = [[w,u,v],[u+,A,0],[v+,0,B]]")
worst=[0,0]
for _ in range(4000):
    a,b=rng.integers(1,4,2); ra,rb=rng.integers(0,a+1),rng.integers(0,b+1); g=lambda n,k:rng.normal(size=(n,k))+1j*rng.normal(size=(n,k))
    X,Y=g(a,ra),g(b,rb); A,B=X@X.conj().T,Y@Y.conj().T; u=(X@g(ra,1)).conj().T if ra else np.zeros((1,a)); vv=(Y@g(rb,1)).conj().T if rb else np.zeros((1,b))
    pi=lambda A:pinv(A,rcond=1e-10,hermitian=True); w1=(u@pi(A)@u.conj().T).real[0,0]; w2=(vv@pi(B)@vv.conj().T).real[0,0]; tight=np.block([[np.array([[w1+w2]]),u,vv],[u.conj().T,A,np.zeros((a,b))],[vv.conj().T,np.zeros((b,a)),B]])
    s=norm(tight)+1; worst[0]=min(worst[0],eigvalsh(tight)[0]/s); worst[1]=min(worst[1],eigvalsh(np.block([[np.array([[w1]]),u],[u.conj().T,A]]))[0]/s,eigvalsh(np.block([[np.array([[w2]]),vv],[vv.conj().T,B]]))[0]/s)
print("    4000 random W with zero modes, corner as small as is legal: least eigenvalues of W and of its two parts %.0e, %.0e"%(worst[0],worst[1]))
# random laws: species 1 (qubit) x species 2 (qubit) x helper (qubit), field with 3 values
def rc(n): return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
def build(cross):
    nz=3; ops=[]; H=[]
    for z in range(nz):
        h1,h2=rc(2),rc(2); H.append(np.kron(np.kron(h1+h1.conj().T,I)+np.kron(I,h2+h2.conj().T),I))
    for z in range(nz):
        for zz in range(nz):
            if cross: ops.append((z,zz,.6*np.kron(np.kron(rc(2),I)+np.kron(I,rc(2))+rng.normal()*np.eye(4),I)))
            else:     ops+= [(z,zz,.6*np.kron(np.kron(rc(2)+rng.normal()*I,I),I)),(z,zz,.6*np.kron(np.kron(I,rc(2)+rng.normal()*I),I))]
    return H,ops
def run(H,ops,t=.25):
    nz=3;d=8; Id=np.eye(d); S=np.zeros((nz*d*d,nz*d*d),complex); b=lambda z:slice(z*d*d,(z+1)*d*d); sup=lambda A,B:np.kron(A,B.T)
    for z in range(nz): S[b(z),b(z)]+=-1j*(sup(H[z],Id)-sup(Id,H[z]))
    for z,zz,K in ops: S[b(z),b(zz)]+=sup(K,K.conj().T); Q=K.conj().T@K; S[b(zz),b(zz)]-=.5*(sup(Q,Id)+sup(Id,Q))
    p1=rng.normal(size=2)+1j*rng.normal(size=2);p1/=norm(p1);bell=np.array([1,0,0,1])/np.sqrt(2);psi=np.kron(p1,bell); r=np.zeros((nz,d,d),complex); r[0]=np.outer(psi,psi.conj())
    out=(expm(S*t)@r.reshape(-1)).reshape(nz,d,d); return min(neg(out[z],2,4) for z in range(nz)),neg(sum(out),2,4),abs(np.trace(sum(out))-1)
for cross in (False,True):
    R=np.array([run(*build(cross)) for _ in range(60)]); print("   ","jumps that act on L+M together " if cross else "passes the condition           ","60 random laws: least eigenvalue, field's end value known %.1e, forgotten %.1e (trace error %.0e)"%(R[:,0].min(),R[:,1].min(),R[:,2].max()))
