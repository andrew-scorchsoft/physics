# rhat = a*G_reg in 4D as an exact power series in V=pi tau^4/24 (units of l_k).
# transform of V^j: (pi/24)^j * 4 pi 2^(4j+1) (2j)! (2j+1)! z^(j+1), z=p^-4;  1+rtilde=1/(1-ftilde)
from mpmath import mp, mpf, pi, factorial, exp, sqrt, quad
import sys
def series(b,N=700,dps=260):
    """b_k: U_eps(n)=eps E b_Bin(n,eps); fbar(V)=e^-V sum b_k V^k/k!"""
    mp.dps=dps
    c=[(pi/24)**j*4*pi*mpf(2)**(4*j+1)*factorial(2*j)*factorial(2*j+1) for j in range(N)]
    f=[]
    for j in range(N):
        f.append(sum(mpf(b[k])/factorial(k)*(-1)**(j-k)/factorial(j-k) for k in range(min(j,len(b)-1)+1)))
    ft=[f[j]*c[j] for j in range(N)]
    # r = f + f*r in z-series (index j means z^(j+1))
    r=[]
    for j in range(N):
        s=ft[j]
        for i in range(j): s+=ft[i]*r[j-1-i]
        r.append(s)
    return [r[j]/c[j] for j in range(N)]
def ev(R,tau):
    V=pi*mpf(tau)**4/24; s=mpf(0)
    for q in reversed(R): s=s*V+q
    return s
