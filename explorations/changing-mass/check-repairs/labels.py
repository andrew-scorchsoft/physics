"""Theorem E's mean and mean square for a background that ISN'T a product: a switch in time, mu=1 then 3. tau=6, rho=1."""
import numpy as np, math
from scipy.special import jv
rng=np.random.default_rng(7); tau=6.; L=tau/math.sqrt(2); V=L*L; S=200000; s=[]
for _ in range(S):
    n=rng.poisson(V); p=rng.random((n,2)); mu=np.where(p.sum(1)<1,1.,3.)
    a,b=int((mu==1).sum()),int((mu==3).sum()); e=np.convolve([math.comb(a,k) for k in range(a+1)],[math.comb(b,k)*3.**k for k in range(b+1)])
    s.append(.5*sum((-.5)**k*e[k]/math.factorial(k) for k in range(len(e))))
s=np.array(s); M1=2*V; k=(5*V)/(2*M1); X=math.sqrt(2*M1)
print(f"mean {s.mean():.5f}+-{s.std()/S**.5:.5f}, formula {jv(0,X)/2:.5f}; mean square {np.mean(s*s):.5f}+-{np.std(s*s)/S**.5:.5f}, formula {sum(k**j/math.factorial(j)*jv(j,X)**2 for j in range(60))/4:.5f}")
