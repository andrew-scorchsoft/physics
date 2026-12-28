"""K1 without a full solve: trace norm by random vectors and Lanczos, so bigger webs and narrower blobs. Same definition as floor4.py.
Also the mean square of the random part against the white-noise value. Usage: floorS.py N seed links.so nvec sig..."""
from web4 import *
N,seed,nv=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]); rng=np.random.default_rng(seed); p,T=sprinkle(4,N,rng); D=link_rule(p,sys.argv[3]); M=mean_rule(p); R=(D-M).tocsr()
def tn(X,F,k=70):
    o=[];h=[]
    for _ in range(nv):
        g=rng.choice([-1.,1.],F.shape[1]); Q=np.zeros((k,len(g))); Q[0]=g/len(g)**.5; al=[];be=[]
        f=lambda u:F.T@(X@(F@u))
        for j in range(k):
            w=-f(f(Q[j])); al.append(w@Q[j])
            for _ in (0,1): w-=Q[:j+1].T@(Q[:j+1]@w)
            if j+1<k: b=np.linalg.norm(w); be.append(b); Q[j+1]=w/b
        l,V=np.linalg.eigh(np.diag(al)+np.diag(be,1)+np.diag(be,-1)); o.append(len(g)*(V[0]**2@np.sqrt(np.maximum(l,0)))); h.append(len(g)*al[0])
    return np.mean(o),np.std(o)/max(1,nv-1)**.5,np.mean(h)
print(f"N={N} T={T:.2f} seed={seed} links/point {D.nnz/N:.1f}",flush=True); s2=D.multiply(D).sum()/N   # kappa^2 * links
for s in map(float,sys.argv[5:]):
    F,c=blobs(p,T,s,1.4,rng); vac=1/(16*pi**2*s*s); H0=vac/s**2; q=[(tn(X,F),) for X in ((D,M,R) if s>1.2 else (R,))]; f=c/2/N/vac
    print(f"  sigma={s} | over ordinary vacuum: "+" ".join(f"{n} {f*x[0][0]:.4f}+-{f*x[0][1]:.4f}" for n,x in zip(("links","average","random part")[-len(q):],q))+f" | random part * sigma^4 {f*q[-1][0][0]*s**4:.4f} | mean square of random part / (kappa^2 links H0^2) {q[-1][0][2]*c*c/N/(s2*H0**2):.3f}",flush=True)
