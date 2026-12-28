"""D=3 webs in a box of side L*R. Norm of A - Abar (sampled on the points) for three rules on pairs with
0.3<s<2.5, R<|w0|<2R:  link;  odd (odd number of points between);  marked (link, and both ends carry an iid coin = 1).
The last is NOT a recipe from the web: a control, where the theorem fails and the norm shouldn't fall."""
import numpy as np, sys
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
s0,s1=.3,2.5; L=3.; pad=2.; c=np.pi/12
rng=np.random.default_rng(7)
def run(R):
    S=L*R; n=rng.poisson(S*(S+2*pad)**2)
    X=np.c_[rng.uniform(0,S,n),rng.uniform(-pad,S+pad,(n,2))]; X=X[np.argsort(X[:,0])]
    inn=((X[:,1:]>0)&(X[:,1:]<S)).all(1)
    I=[];J=[];K=[];SS=[];T=[]
    for i in np.flatnonzero(inn):
        hi=np.searchsorted(X[:,0],X[i,0]+2*R)
        d=X[i+1:hi]-X[i]; q=d[:,0]**2-d[:,1]**2-d[:,2]**2
        m=np.flatnonzero((q>0)&(q<s1)); d=d[m];q=q[m]
        if not len(m): continue
        e=d[:,None]-d[None]; Q=e[...,0]**2-e[...,1]**2-e[...,2]**2
        k=((Q>0)&(e[...,0]>0)).sum(1)       # points strictly between x and each y
        ok=(q>s0)&(d[:,0]>R)&inn[m+i+1]
        I+= [i]*ok.sum(); J+=list(m[ok]+i+1); K+=list(k[ok]); SS+=list(q[ok]); T+=list(d[ok,0]/R)
    I,J,K=map(np.array,(I,J,K));SS=np.array(SS);T=np.array(T)
    a=np.exp(4-1/((T-1)*(2-T)))/R; V=c*SS**1.5
    coin=rng.random(n)<.5
    N=inn.sum(); idx=np.cumsum(inn)-1; I=idx[I];J=idx[J]; cn=coin[inn]
    f=lambda w: (lambda M:M+M.T)(csr_matrix((w,(I,J)),shape=(N,N)))
    nm=lambda M: abs(eigsh(M,k=1,which='LM',return_eigenvectors=False,tol=1e-3)[0])
    res=[]
    for name,D,q in (("link",K==0,np.exp(-V)),("odd",K%2==1,(1-np.exp(-2*V))/2),("marked",(K==0)&cn[I]&cn[J],np.exp(-V)/4)):
        res.append((name,nm(f(a*(D-q))),nm(f(a*q)),D.mean()/q.mean()))
    print(f"R={R:5.1f} N={N:6d} deg={2*len(I)/N:6.1f}  "+"  ".join(f"{r[0]}: |A-Abar|={r[1]:.3f} |Abar|={r[2]:.3f} ratio={r[1]/r[2]:.3f} (mean chk {r[3]:.3f})" for r in res),flush=True)
for R in (3,4.5,6,8,11,14): run(R)
