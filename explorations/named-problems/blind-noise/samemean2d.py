"""Direct kernel K(n) whose sprinkling average equals the mean Green function of a local rule U(n) exactly (D=2):
K(n)=sum_i C(n,i) g_i/i!, from e^V gbar(V)=sum K(n)V^n/n!."""
from mpmath import mp,mpf,binomial,factorial as F,nstr
from exact2d import *
mp.dps=200
for name,U in [("sork2 1",sork(1)),("sork2 .3",sork('.3')),("sork2 .1",sork('.1')),("link -1",lambda n:-1 if n==0 else 0)]:
    g=resolvent(fromU(U,201)); K=[sum(binomial(n,i)*g[i]/F(i) for i in range(n+1)) for n in range(201)]
    print(name,[nstr(K[n],4) for n in (0,1,2,3,4,6,8,10,15,20,30,50,100,150,200)]," max|K| to n=200:",nstr(max(abs(k) for k in K),5))
