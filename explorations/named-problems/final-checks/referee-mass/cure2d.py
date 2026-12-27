# Theorem 6: explicit cubic step against the cure, on random 2D orders. Checks the pathwise bound
# T_N=sum lambda|phi|^3 <= (rho sup|KJ|/M)((1+M/a)^N-1), rho=1, K=1/2 (M=1/2) or link kernel, J=1 at the bottom element.
import numpy as np
rng=np.random.default_rng(1); lam=1.0; bad=0; mx=0; blow=0
for a in (0.5,2.0):
  for s in range(400):
    n=rng.integers(3,30); p=rng.random((n,2)); p=p[np.argsort(p[:,0])]; R=(p[:,None,0]<p[None,:,0])&(p[:,None,1]<p[None,:,1])
    for kind in (0,1):
        cnt=(R.astype(int)@R.astype(int)); K=np.where(R,0.5,0) if kind==0 else np.where(R&(cnt==0),0.5,0)
        L0=0.5*(np.ones(n) if kind==0 else (R.sum(0)==0))
        ph=np.zeros(n); ex=np.zeros(n)
        for i in range(n):
            rhs=L0[i]-lam*(K[:i,i]@ph[:i]**3); r=np.roots([a*lam,0,1,-rhs]); ph[i]=r[np.abs(r.imag).argmin()].real
            with np.errstate(all='ignore'): ex[i]=L0[i]-lam*(K[:i,i]@ex[:i]**3)
        T=lam*(np.abs(ph)**3).sum(); B=0.5/0.5*((1+0.5/a)**n-1); bad+=T>B*(1+1e-9); mx=max(mx,T/B); blow+= not (np.abs(ex)<1e6).all()
print("bound violated:",bad,"of 1600; largest T/bound",mx,"; explicit rule above 1e6 in",blow,"runs")
# deterministic arrangement in the proof: k unrelated, then a chain of links
for k in (24,40,80):
    f=[-lam*0.5*k*0.5**3+0.0]  # links kernel, K(empty)=1/2
    for _ in range(5): f.append(-lam*0.5*f[-1]**3)
    print(k,["%.3g"%v for v in f])
