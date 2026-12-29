"""Where the fixed web matters. D=2, rho=m=1, mass inserted. Two webs share a fraction q of their points (each web is an
ordinary sprinkling). Claim: E[G_C(0,x) G_C'(0,x)] = g^2 + q (m^4/rho) g^2 * (itself), so the rate solves p(p+4m^2)=(q m^4/2rho)^2, sigma=sqrt p.
q=1: usual mean square. q=0: square of the average, no growth."""
import numpy as np
from scipy.special import j0
rng=np.random.default_rng(4)
def G(u,v,L):
    o=np.argsort(u+v); u=np.r_[u[o],L]; v=np.r_[v[o],L]; n=len(u); f=np.zeros(n)
    for i in range(n): f[i]=.5-.5*f[:i][(u[:i]<u[i])&(v[:i]<v[i])].sum()
    return f[-1]
def theory(q,T,K=60):
    # f(tau)=sum a_k t^{2k}; in D=2, t^{2i} * t^{2j} -> i!^2 j!^2/((i+j+1)!^2) t^{2(i+j+1)} * 1/2 (V-convolution)
    import mpmath as mp; mp.mp.dps=60
    # normalised basis e_k=(t^2/2)^k/k!^2 : e_i*e_j=e_{i+j+1}.  (1/4)J0^2 in it:
    N=4*K; g=[mp.mpf(0)]*N
    for k in range(N): g[k]=mp.mpf(1)/4*(-1)**k*mp.binomial(2*k,k)*mp.mpf(2)**(-k)
    M=[mp.mpf(0)]*N
    for k in range(N): M[k]=g[k]+q*mp.fsum(g[i]*M[k-1-i] for i in range(k))
    x=mp.mpf(T)**2/2
    return float(mp.fsum(M[k]*x**k/mp.factorial(k)**2 for k in range(N)))
for T,n in ((10,20000),(16,8000)):
    L=T/2**.5
    for q in (0,.5,1):
        r=[]
        for _ in range(n):
            a=rng.poisson(q*L*L); b,c=rng.poisson((1-q)*L*L,2); A,B,C=[rng.random((k,2))*L for k in (a,b,c)]
            X=np.r_[A,B]; Y=np.r_[A,C]; r.append(G(X[:,0],X[:,1],L)*(G(Y[:,0],Y[:,1],L)))
        r=np.array(r); s=np.sqrt(2*(np.sqrt(1+q*q/16)-1))
        print(f"T={T} q={q}: webs {r.mean():.4f} +- {r.std()/n**.5:.4f}   formula {theory(q,T):.4f}   late rate {s:.4f}",flush=True)
