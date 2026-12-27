"""Second, independent route to the convolution kernel k(v) of g27_linear_norm.py:
Laplace transform.  X(r) solves (s X + c0 X')' = X/(2 r^3), c0=(1-1/r)/2, regular at r=1.
k^(s)=X(inf)/X(1)-1.  Frobenius start, DOP853, asymptotic matching at large r,
Abate-Whitt Euler inversion (M=11..; Re s>0 only)."""
import numpy as np
from math import comb
from scipy.integrate import solve_ivp
def khat(s):
    # X=sum a_n t^n, t=r-1 : r^3(sX'+ (c0X')')=X/2 with c0=t/(2r), c0'=1/(2r^2)
    # => r^3 s X' + r^2 t X''/2 + r X'/2 = X/2
    a=[1.0+0j]; n=0
    P3=[1,3,3,1]; P2=[1,2,1]
    for n in range(40):
        g=lambda j:(a[j] if 0<=j<len(a) else 0)
        rhs=g(n)/2
        for q in range(1,4): rhs-=s*P3[q]*(n-q+1)*g(n-q+1) if n-q+1>=1 else 0
        for q in range(1,3): 
            m=n-q+1
            if m>=1: rhs-=P2[q]*m*(m-1)/2*g(m)
        if n>=1: rhs-=n*g(n)/2
        a.append(rhs/((n+1)*(s+n/2+.5)))
    t=.1; a=np.array(a); p=np.arange(41)
    X=(a*t**p).sum(); Xp=(p[1:]*a[1:]*t**(p[1:]-1)).sum()
    R=max(60.,40/abs(s))
    def f(r,y): return [y[1],2*r/(r-1)*(y[0]/(2*r**3)-s*y[1]-y[1]/(2*r*r))]
    if s.real*0+abs(s)*0==0:
        q=solve_ivp(f,(1+t,R),[X,Xp],method='DOP853',rtol=1e-12,atol=1e-14)
    X=q.y[0,-1]
    # asymptotic X=Xinf*sum b_n r^-n
    b=[1+0j,0j]
    # insert X=sum b_n x^n : s X'+c0X''+c0'X' = X x^3/2 ; d/dr r^-n=-n r^-(n+1)
    for n in range(2,25):
        g=lambda j:(b[j] if j>=0 else 0)
        # coeff r^-(n+1): -s n b_n + 1/2 (n-1) n b_{n-1} -1/2 (n-2)(n-1) b_{n-2} -1/2 (n-2) b_{n-2} - b_{n-2}/2=0
        b.append((.5*n*(n-1)*g(n-1)-.5*((n-2)*(n-1)+(n-2)+1)*g(n-2))/(s*n))
    ser=sum(b[n]*R**-n for n in range(25))
    return X/ser-1
def euler(v,M=11):
    n=2*M; A=18.4
    s=[khat((A+2j*np.pi*k)/(2*v)) for k in range(0,16+M+1)]
    base=np.exp(A/2)/v
    part=np.cumsum([ .5*s[0].real]+[(-1)**k*s[k].real for k in range(1,16+M+1)])
    return base*sum(comb(M,j)*2.**-M*part[16+j] for j in range(M+1))
if __name__=='__main__':
    from g27_linear_norm import kernel_table
    t,k,_,_=kernel_table(N=150)
    for v in (.5,1,3,10,30,100):
        i=np.searchsorted(t,v); print(v,'Laplace %.8f'%euler(t[i]),'time-domain %.8f'%k[i])
