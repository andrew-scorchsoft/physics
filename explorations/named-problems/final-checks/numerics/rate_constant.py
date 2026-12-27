"""Theorem B's constant for three smeared operators, by power series only (no Bessel functions, no time stepping).
In 4D, V^j has Laplace transform V-> const s^-(2j+2), so 1/(1-U) is a recursion on coefficients.
f(V)=exp(-V) sum a_k V^k/k!, field rule B phi = -F0 phi + int f phi, so U-bar = f/F0 in units of the nonlocality length."""
from mpmath import mp,mpf,factorial as F,pi,quad,sqrt
import sys; mp.dps=420; N=1000
def const(a,F0,T=7,name=""):
    c=pi/24; w=[sum(mpf(a[k])*mpf(-1)**(j-k)/(F(j-k)*F(k)) for k in range(min(j+1,len(a))))/F0 for j in range(N)]
    H=[pi*mpf(2)**(4*j+3)*F(2*j+1)*F(2*j) for j in range(N)]      # int tau^{4j} e^{-px} over the cone = H_j p^{-(4j+4)}
    t=[w[j]*c**j*H[j] for j in range(N)]; r=[mpf(0)]*N
    for n in range(N): r[n]=t[n]+mp.fdot(t[:n],r[n-1::-1] if n else [])
    co=[r[j]/H[j] for j in range(N)]; g=lambda x:mp.polyval(co[::-1],mpf(x)**4); h=mpf(1)/16
    # Simpson for int tau g^2
    n=int(T/h); f=[i*h*g(i*h)**2 for i in range(n+1)]; I=h/3*(f[0]+f[n]+4*sum(f[1:n:2])+2*sum(f[2:n:2]))
    print(name,"int tau g^2 up to",T,"=",mp.nstr(I,7)," rate constant sqrt(pi I) =",mp.nstr(sqrt(pi*I),6)," g(T) =",mp.nstr(g(T),3),flush=True)
A={"K5":["1","-11.162625","34.121125","-54.2645","47.01","-16.704"],"K7":["1","-9.4855703125","23.463140625","-27.0155703125","13.553","-7.028","15.844","-10.331"]}
F0=lambda a:3*sum(mpf(x)*sum(mpf(1)/i for i in range(1,k+1)) for k,x in enumerate(a))   # Kaneko: F0 = 3 sum a_k H_k
if __name__=="__main__":
    k=sys.argv[1]; print(k,"F0 =",mp.nstr(F0(A[k]),9)); const([mpf(x) for x in A[k]],F0(A[k]),name=k)
