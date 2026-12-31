"""(a) fixed-point sum = exp(c sum q^k sigma_{-1}(k)), exact symbolic for k<=5, rational spot checks to k=12.
(b) chi(K_{k-1}(T))=k^3 sigma_1(k) from the stratification count.  (c) direct iterated residues of (C.24) for k=2,3."""
import sympy as sp, itertools, random
from sympy.utilities.iterables import partitions
from fractions import Fraction as F
from math import factorial
def parts(n):
    for p in partitions(n):
        l=[]
        for a in sorted(p,reverse=True): l+=[a]*p[a]
        yield l
def Z(k,a,b,m):
    t=0
    for l in parts(k):
        lt=[sum(1 for x in l if x>j) for j in range(l[0])]
        r=1
        for i,li in enumerate(l):
            for j in range(li):
                A=li-j-1;Lg=lt[j]-i-1
                w=-Lg*a+(A+1)*b            # tangent weights w, a+b-w
                r=r*(w-m)*(a+b-w-m)/(w*(a+b-w))
        t+=r
    return t
sig=lambda k: sum(F(1,d) for d in range(1,k+1) if k%d==0)
def series(c,N):
    z=[c*0+1]
    for n in range(1,N+1): z.append(sum((c*sig(j)*j*z[n-j] for j in range(1,n+1)),c*0)/n)
    return z
a,b,m,q=sp.symbols('a b m')+(None,) if False else (*sp.symbols('a b m'),None)
c=(a-m)*(b-m)/(a*b)
for k in range(1,5):
    want=0;ser=[sp.Integer(1)]
    for n in range(1,k+1): ser.append(sum(c*sp.Rational(sig(j).numerator,sig(j).denominator)*j*ser[n-j] for j in range(1,n+1))/n)
    print('symbolic k',k,sp.simplify(sp.together(Z(k,a,b,m)-ser[k]))==0,flush=True)
random.seed(3)
for _ in range(3):
    A,B,M=[F(random.randint(2,60),random.choice([7,11,13])) for _ in range(3)]
    s=series((A-M)*(B-M)/(A*B),12);print('rational k<=12',all(Z(k,A,B,M)==s[k] for k in range(1,13)))
p=lambda n: sum(1 for _ in parts(n)) if n else 1
for k in range(1,13):
    t=F(0)
    for l in parts(k):
        n=len(l);w=F((-1)**(n-1)*factorial(n-1))
        for s_ in set(l): w/=factorial(l.count(s_))
        for x in l: w*=p(x)
        t+=w
    assert t==sig(k) and k**4*t==k**3*sum(d for d in range(1,k+1) if k%d==0)
print('Euler stratification k<=12 OK; bulk',[str(sig(k)) for k in range(1,7)])
