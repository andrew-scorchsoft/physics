"""K1. Least possible blob variance for ANY state, averaged over the blob's position, and its random part. Usage: floor4.py N seed links.so sig..."""
from web4 import *
from scipy.linalg import eigvalsh
N,seed=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(seed); p,T=sprinkle(4,N,rng); D=link_rule(p,sys.argv[3]); M=mean_rule(p)
print(f"N={N} T={T:.2f} seed={seed} links/point {D.nnz/N:.1f} mean rule {abs(M).sum()/KA/N:.1f}",flush=True)
def tn(A): A=A.toarray(); A=A.T@A; return np.sqrt(np.maximum(eigvalsh(A,overwrite_a=True,check_finite=False),0)).sum()
for s in map(float,sys.argv[4:]):
    F,c=blobs(p,T,s,1.4,rng); vac=1/(16*pi**2*s*s); a,b=[(F.T@(X@F)).tocsr()*c for X in (D,M)]; q=[tn(x)/2/N/vac for x in ((a-b,) if '--all' not in os.environ.get('Q','--all') or F.shape[1]>9000 else (a,b,a-b))]
    print(f"  sigma={s} modes={F.shape[1]} | over ordinary vacuum, per volume: "+("links %.4f average %.4f "%tuple(q[:2]) if len(q)==3 else "")+f"random part {q[-1]:.4f}, times sigma^4 {q[-1]*s**4:.4f}",flush=True)
