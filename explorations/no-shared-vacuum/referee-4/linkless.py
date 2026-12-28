"""How big can a set of points be if no two of them are linked?
Sprinkle N points in a causal diamond (D = 2, 3, 4), keep Hasse links.
UPPER BOUND (rigorous for the sample, up to rounding): if f is the 0/1 vector of a linkless set F and A is any symmetric
matrix supported on links, f.A f = 0, so |F| = f.(J - A)f/|F| <= lambda_max(J - A), J = all ones.
A = t * d^-g * (weights w(|dt|) = |dt|^-a) * d^-g; t, a, g are searched over a few values.
LOWER BOUND: greedy + (1,2)-style random local search finds an actual linkless set.
Usage: linkless.py seed. The N=16000 rows of linkless.txt used seed 2, 40 sweeps and the order D=3,4,2."""
import sys, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def sprinkle(D,N):
    P=np.empty((0,D))
    while len(P)<N:
        X=rng.uniform(-1,1,(8*N,D)); r=np.sqrt((X[:,1:]**2).sum(1)); P=np.vstack([P,X[r+abs(X[:,0])<1]])
    P=P[:N]; return P[np.argsort(P[:,0])]
def links(P):
    N=len(P); C=np.zeros((N,N),np.float32)
    for i in range(N):
        d=P[i+1:]-P[i]; C[i,i+1:]=d[:,0]**2>(d[:,1:]**2).sum(1)
    return sp.csr_matrix((C>0)&((C@C)<.5))
def lam(A,N):
    op=LinearOperator((N,N),matvec=lambda v:np.full(N,v.sum())-A@v,dtype=float)
    return eigsh(op,k=1,which='LA',tol=1e-4,return_eigenvectors=False)[0]
def upper(P,L):
    N=len(P); c=L.tocoo(); dt=P[c.col,0]-P[c.row,0]; best=(N,)
    for a in (0,.5,1.):
        W=sp.csr_matrix((dt**-a,(c.row,c.col)),(N,N)); W=(W+W.T).tocsr(); d=np.asarray(W.sum(1)).ravel()+1e-9
        d=np.maximum(d,.1*d.mean())
        for g in (0,.25,.5):
            B=sp.diags(d**-g)@W@sp.diags(d**-g); B=(B/B.sum()*N).tocsr()      # mean row sum 1
            f=lambda lt:lam(np.exp(lt)*B,N)
            lo,hi=np.log(N*.05),np.log(N*3.)                                   # golden search, function is convex in t
            G=(5**.5-1)/2; x1,x2=hi-G*(hi-lo),lo+G*(hi-lo); f1,f2=f(x1),f(x2)
            for _ in range(7):
                if f1<f2: hi,x2,f2=x2,x1,f1; x1=hi-G*(hi-lo); f1=f(x1)
                else: lo,x1,f1=x1,x2,f2; x2=lo+G*(hi-lo); f2=f(x2)
            m=min(f1,f2)
            if m<best[0]: best=(m,a,g)
    return best
def lower(L,sweeps=60):
    S=(L+L.T).tocsr(); N=S.shape[0]; nb=[S.indices[S.indptr[i]:S.indptr[i+1]] for i in range(N)]
    f=np.zeros(N,bool); k=np.zeros(N,int); best=0                            # k = chosen neighbours
    def add(i):
        for j in nb[i][f[nb[i]]]: f[j]=False; k[nb[j]]-=1
        f[i]=True; k[nb[i]]+=1
    for i in np.argsort([len(x) for x in nb]):
        if k[i]==0: add(i)
    for s in range(sweeps):
        for i in rng.permutation(N):
            if not f[i] and k[i]<=1: add(i)
        best=max(best,f.sum())
    return best
if __name__=="__main__":
    for D,Ns in ((2,(500,2000,6000)),(3,(500,2000,6000)),(4,(500,2000,6000))):
        for N in Ns:
            P=sprinkle(D,N); L=links(P); u=upper(P,L); l=lower(L)
            print(f"D={D} N={N:5d} links per point {2*L.nnz/N:6.1f}   largest linkless share: at least {l/N:.3f}, at most {u[0]/N:.3f}  (a,g)={u[1:]}",flush=True)
