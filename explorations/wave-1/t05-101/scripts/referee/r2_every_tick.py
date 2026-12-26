"""Can watching slow EVERY transition of a d-level clock, killing none, with every tick beating the limit?
Weak watching: second-order formula.  a=(i,j), W0=E_i-E_j>0, S=dissipator (Hermitian jumps => S Hermitian).
 slowdown d_a = sum_b |S_ab|^2/(W0_a-W0_b), rate G_a=-S_aa, ratio r_a = G_a/sqrt(2 W0_a d_a). Limit says r_a>=1.
We minimise the WORST ratio max_a r_a. Then check winners by exact diagonalisation."""
import numpy as np, sys
from scipy.optimize import minimize
from r1_attack_lib import gen
def unpack(x,d,m):
    E=np.zeros(d);E[1:]=np.cumsum(np.exp(x[:d-1])) ;E/=E[-1]
    Ls=[];p=d-1
    for _ in range(m):
        A=x[p:p+d*d].reshape(d,d);p+=d*d
        Ls.append((np.tril(A)+np.tril(A,-1).T)+1j*(np.triu(A,1)-np.triu(A,1).T))
    return E,Ls
def ratios(E,Ls):
    d=len(E);S=gen(np.zeros((d,d)),Ls)
    w=(E[:,None]-E[None,:]).ravel()
    up=np.where(w>1e-9)[0];D=w[up][:,None]-w[None,:]
    with np.errstate(all='ignore'): T=np.where(np.abs(D)>1e-9,np.abs(S[up])**2/D,0)
    sh=T.sum(1);G=-S[up,up].real
    return w[up],sh,G
def cost(x,d,m,uniform):
    E,Ls=unpack(x,d,m);w,sh,G=ratios(E,Ls)
    q=2*w*sh/(G**2+1e-300)              # =1/r^2, must be >1 for all to break the limit
    f=-np.log(np.sum(np.exp(-30*np.clip(q,-5,50))))/30
    pen=0
    if uniform: e=sh/w; pen=30*np.std(e)**2/(np.mean(e)**2+1e-300)
    return -f+pen
if __name__=="__main__":
    rng=np.random.default_rng(5)
    for d,m,n in [(2,1,6),(3,1,40),(3,2,30),(4,1,25),(4,2,10),(5,1,8)]:
      for uni in (0,1):
        best=(9,None)
        for t in range(n if d<5 else 5):
            x=rng.normal(size=d-1+m*d*d)
            r=minimize(cost,x,args=(d,m,uni),method="L-BFGS-B",options=dict(maxiter=150 if d>3 else 400,maxfun=10**6))
            if r.fun<best[0]: best=(r.fun,r.x)
        E,Ls=unpack(best[1],d,m);w,sh,G=ratios(E,Ls);q=2*w*sh/G**2
        print(f"d={d} jumps={m} same-fraction={uni}: worst r = {1/np.sqrt(max(q.min(),1e-9)):.4f}; e spread {np.std(sh/w)/abs(np.mean(sh/w)):.1e}; E={np.round(E,4)}",flush=True)
        np.save(sys.argv[1]+f"/b{d}{m}{uni}.npy",best[1])
