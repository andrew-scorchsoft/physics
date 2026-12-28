"""Non-perturbative check on tiny causal sets (4D-type links or 2D chains): build S=ordered prod exp(-i g phi^n/n!) in a truncated Fock space
and compare 1-|<0|S|0>|^2 with g^2*Var(V) from Wick's theorem (tadpoles included)."""
from glow import *; from functools import reduce
def test(dim,N,seed,k,gs,nm):
    r=np.random.default_rng(seed)
    X,T=diamond(dim,N,r,poisson=False)
    G=KA(upper(X,dim),dim,0.); D=G.T-G; w,v=np.linalg.eigh(1j*D); p=w>1e-9; V=v[:,p]*np.sqrt(w[p]); M=V.shape[1]
    W=V@V.conj().T; d=np.diag(W).real
    if k==3: pred=(W**3).sum().real/6+ (np.outer(d,d)*W).sum().real/4
    else: pred=(W**4).sum().real/24+(np.outer(d,d)*W**2).sum().real/8
    a=np.diag(np.sqrt(np.arange(1,nm)),1); I=np.eye(nm); dimF=nm**M
    ops=[reduce(np.kron,[a if i==j else I for i in range(M)]) for j in range(M)]
    phi=[sum(V[x,j]*ops[j]+np.conj(V[x,j])*ops[j].T for j in range(M)) for x in range(N)]
    fac={3:6,4:24}[k]; eg=[np.linalg.eigh(f) for f in phi]
    out=[]
    for g in gs:
        psi=np.zeros(dimF,complex); psi[0]=1
        for x in range(N): e,Q=eg[x]; psi=Q@(np.exp(-1j*g*e**k/fac)*(Q.conj().T@psi))
        P=1-abs(psi[0])**2; out.append((g,P/(g*g*pred),P))
    return M,pred,out
for dim,N,k,nm in ((2,4,3,36),(2,4,4,36),(2,6,3,12),(2,6,3,14),(2,6,4,14)):
    M,p,o=test(dim,N,5,k,(.003,.01,.03,.1,.3,1,3),nm); print("dim",dim,"N",N,"phi^%d"%k,"modes",M,"cut",nm,"Var %.4g"%p," ".join("g=%g: P/(g^2Var)=%.4f (P=%.3g)"%z for z in o))
