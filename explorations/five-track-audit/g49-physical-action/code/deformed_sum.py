"""Independent: undeformed-vs-deformed instanton sums for U(1) with adjoint mass m. Sum over partitions of prod over boxes,
centred part = full/(centre-of-mass factor). Test  sum_k q^k F_k = exp(a sum_k sigma_{-1}(k) q^k)."""
from sympy import symbols, Rational as Q, divisors, simplify, exp, series, partition
from sympy.utilities.iterables import partitions
import random
def F(k,e1,e2,m):
    t=0
    for p in partitions(k):
        lam=sorted([a for a,n in p.items() for _ in range(n)],reverse=True); lt=[sum(1 for a in lam if a>j) for j in range(lam[0])]
        z=Q(1)
        for i,row in enumerate(lam):
            for j in range(row):
                A=row-j-1; L=lt[j]-i-1
                for E in (e1*(L+1)-e2*A, -e1*L+e2*(A+1)): z*=(E-m)/E
        t+=z
    return t
sig=lambda k: sum(Q(1,d) for d in divisors(k))
random.seed(1)
for _ in range(3):
    e1,e2,m=[Q(random.randint(1,40),random.randint(1,9)) for _ in range(3)]
    f=[1]+[F(k,e1,e2,m) for k in range(1,7)]; a=f[1]
    # log series
    l=[0]*7
    for n in range(1,7): l[n]=f[n]-sum(Q(j,n)*l[j]*f[n-j] for j in range(1,n))
    print("a=",a," a formula ok:",a==(e1-m)*(e2-m)/(e1*e2)," log coeff / a =",[l[n]/a for n in range(1,7)]," = sigma_-1:",all(l[n]==a*sig(n) for n in range(1,7)))
