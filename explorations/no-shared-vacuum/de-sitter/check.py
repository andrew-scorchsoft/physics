"""Independent checks. (1) W_SJ from the Hermitian matrix i Delta itself, not from Delta^2.
(2) The explicit finite state of PROOF.md Theorem 3: right commutator, positive, mean as predicted.
(3) A point put exactly at mid-slab: W(o,o) between the two proved bounds, D=4 link rule, rho=2."""
from slab import *
from scipy.linalg import eigh as he
rng=np.random.default_rng(5)
for D,T,m in ((4,1.0,2**.5),(4,1.0,0),(2,1.3,2.3),(2,1.3,0)):
    X=sprinkle(D,T,9,rng); K,_=retarded(D,X,9,m); A=K-K.T; w,V=he(1j*A); P=(V*np.maximum(w,0))@V.conj().T; W=.5*absval(A)[0]
    a=.7; near=np.abs(X[:,0])[None,:]<np.abs(X[:,0])[:,None]; L=A*near; R=a*np.eye(len(X))+.5j*A+L@L.T/(4*a)
    print(f"D={D} m={m:.2f} N={len(X)}: max|Re W difference|={np.abs(P.real-W).max():.1e}, max|Im P - Delta/2|={np.abs(P.imag-A/2).max():.1e}; explicit state: least eigenvalue {he(R,eigvals_only=True)[0]:.1e}, commutator error {np.abs(R-R.T-1j*A).max():.1e}")
print("T | tan T | N | links of o | W(o,o) | lower bound | upper bound | mean links of o's neighbours   (4 webs each)")
k=np.sqrt(2)/(2*pi*np.sqrt(6))
for T in (.6,.8,1,1.15,1.25,1.32,1.37,1.4):
    r=[]
    for s in range(4):
        X=sprinkle(4,T,2,np.random.default_rng(1000+s)); i=int((X[:,0]<0).sum()); X=np.insert(X,i,[0,1,0,0,0],axis=0)
        K,L=retarded(4,X,2,2**.5); A=K-K.T; B=L|L.T; n=B[i].sum(); d=B.sum(1)[B[i]].mean() if n else np.nan
        W=.5*absval(A)[0][i,i]; r.append((len(X),n,W,k/2*np.sqrt(n/d),k/2*np.sqrt(n),d))
        assert n==0 or r[-1][3]-1e-6<=W<=r[-1][4]+1e-6,r[-1]
    r=np.nanmean(r,0); print(f"{T} | {np.tan(T):.2f} | {r[0]:.0f} | {r[1]:.1f} | {r[2]:.4f} | {r[3]:.4f} | {r[4]:.4f} | {r[5]:.1f}",flush=True)
