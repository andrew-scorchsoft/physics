import numpy as np
rng=np.random.default_rng(1)
def rpsd(n,r=None):
    r=r or n; A=rng.normal(size=(n,r))+1j*rng.normal(size=(n,r)); return A@A.conj().T
def sq(P):
    w,v=np.linalg.eigh(P); return (v*np.sqrt(np.clip(w,0,None)))@v.conj().T
def a(n): return np.diag(np.sqrt(np.arange(1,n)),1)
# two boson modes g,h; cutoff padded: states live in levels< K, operators act in K+1
K=3;D=K+1
ag=np.kron(a(D),np.eye(D));ah=np.kron(np.eye(D),a(D))
pad=np.zeros((D*D,K*K));
for i in range(K):
    for j in range(K): pad[i*D+j,i*K+j]=1
best=0;viol=0
for t in range(4000):
    P=rpsd(K*K,rng.integers(1,9));P/=np.trace(P);Q=rpsd(K*K,rng.integers(1,9));Q/=np.trace(Q)
    X=sq(Q)@pad.T@ag@ah@pad@sq(P)
    if t%2: # worst-case contraction
        u,s,vh=np.linalg.svd(X); W=(u@vh).conj().T
    else:
        G=rng.normal(size=(K*K,)*2)+1j*rng.normal(size=(K*K,)*2);W=G/np.linalg.norm(G,2)
    R=sq(P)@W@sq(Q)
    assert np.linalg.eigvalsh(np.block([[P,R],[R.conj().T,Q]])).min()>-1e-8
    lhs=abs(np.trace(pad.T@ag@ah@pad@R))**2
    nh=np.trace(pad.T@ah.T@ah@pad@P).real;ng=np.trace(pad.T@ag.T@ag@pad@Q).real
    x=lhs/(nh*(1+ng));best=max(best,x);viol+=x>1+1e-9
print('Lemma1 max ratio',best,'violations',viol)
# mu
for _ in range(5):
    r,q=rng.uniform(.01,3),rng.uniform(0,5);m=.5*(np.sqrt((1+q)**2+4*r*r)-(1+q));print('mu resid',m*(1+m+q)-r*r)
# literal-reading counterexample: "is it the vacuum? if not, where is it? then push"
N=5
def L(rho):
    out=np.zeros((N+1,N+1),complex);out[0,0]=rho[0,0]
    for x in range(N):
        c=np.zeros(N+1);c[0]=c[1+x]=2**-.5;out+=rho[1+x,1+x]*np.outer(c,c)
    return out
# Choi matrix and PT; shift covariance
Ch=np.zeros(((N+1)**2,)*2,complex)
for i in range(N+1):
    for j in range(N+1):
        E=np.zeros((N+1,N+1));E[i,j]=1;Ch+=np.kron(E,L(E))
T=Ch.reshape((N+1,)*4).transpose(2,1,0,3).reshape(Ch.shape)
print('counterexample: min eig Choi',np.linalg.eigvalsh(Ch).min(),'PT',np.linalg.eigvalsh(T).min())
S=np.eye(N+1);S[1:,1:]=np.roll(np.eye(N),1,axis=0)
r=rpsd(N+1);print('shift cov',abs(L(S@r@S.T)-S@L(r)@S.T).max())
O=np.zeros((N+1,N+1));O[0,0]=1;psi=np.r_[0,rng.normal(size=N)];psi/=np.linalg.norm(psi)
A=[np.outer(np.eye(N+1)[0],np.eye(N+1)[1+x]) for x in range(N)]
print('glow',1-L(O)[0,0].real,' change in <a_x> when psi present',[round(np.trace(Ax@(L(np.outer(psi,psi))-L(O))).real,3) for Ax in A])
print('interference response Tr a L(|psi><O|)',[abs(np.trace(Ax@L(np.outer(psi,np.eye(N+1)[0])))) for Ax in A])
