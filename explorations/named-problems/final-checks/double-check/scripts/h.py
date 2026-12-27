# h(V) as power series: V^j*V^k = H_j H_k/(H_{j+k+1} c0) V^{j+k+1}, H_k=pi 2^{4k+3} (2k+1)! (2k)!
from mpmath import *
import sys
mp.dps=60; c0=pi/24
H=lambda k: pi*mpf(2)**(4*k+3)*factorial(2*k+1)*factorial(2*k)
def coeffs(b,N):
    f=[]
    for n in range(N):
        f.append(sum(b[k]/factorial(k)*(-1)**(n-k)/factorial(n-k) for k in range(len(b)) if k<=n))
    # normalised: f_n V^n = F_n R_n, with (R_j*R_k)=R_{j+k+1}/c0  where R_n=V^n/H_n
    F=[f[n]*H(n) for n in range(N)]; h=[mpf(0)]*N
    for n in range(N):
        h[n]=F[n]+sum(F[j]*h[n-1-j] for j in range(n))/c0
    return f,[h[n]/H(n) for n in range(N)]
if __name__=="__main__":
    for b in ([-1],[1],[-2],[-4,4],[-1,1]):
        f,h=coeffs([mpf(q) for q in b],260)
        print(b,[(t,nstr(sum(h[n]*(c0*t**4)**n for n in range(260)),6)) for t in (0,1,2,3,4,5)])
