# 1) envelope integral of |J1|/x. 2) amplitudes a_n of Theorem 2 for constant weights, natural boundary and branch point.
#
import numpy as np, mpmath as mp
from scipy.special import j1
x=np.linspace(1e-6,4000,8_000_001); y=np.abs(j1(x))/x; env=np.maximum.accumulate(y[::-1])[::-1]
print("envelope integral",np.trapezoid(env,x)+ 2*np.sqrt(2/np.pi)/np.sqrt(4000))
# 2) U=1 on related pairs in 2D: Ubar^{*k}(V)=V^(k-1)/((k-1)!)^2. One step, volume uniform in [b/2,b].
mp.mp.dps=60
def an(F,n,b,K):   # sum_k F_k [t^k] beta(t)^n
    c=[mp.mpf(0)]+[(mp.mpf(b)**k-(mp.mpf(b)/2)**k)/(k*(mp.mpf(b)/2)*mp.factorial(k-1)**2) for k in range(1,K)]
    p=[mp.mpf(1)]+[mp.mpf(0)]*(K-1); e=n; q=c[:]
    def mul(a,d): return [mp.fsum(a[i]*d[k-i] for i in range(k+1)) for k in range(K)]
    while e:
        if e&1:p=mul(p,q)
        q=mul(q,q);e//=2
    return mp.fsum(F(k)*p[k] for k in range(K))
R=2
for name,F in (("lacunary 2^j (natural boundary)",lambda k:mp.mpf(R)**-k if k and k&(k-1)==0 else mp.mpf(0)),
               ("sqrt(1-s/R) (branch point)",lambda k:mp.binomial(mp.mpf(1)/2,k)*(-1)**k*mp.mpf(R)**-k),("exp(-s) (entire)",lambda k:(-1)**k/mp.factorial(k))):
    print(name,"|a_n|^(1/n), expect lim sup near u/R=0.5 or 0:",[(n,mp.nstr(abs(an(F,n,.3,150))**(mp.mpf(1)/n),4)) for n in (8,12,16,24,32,48,64,80)])
