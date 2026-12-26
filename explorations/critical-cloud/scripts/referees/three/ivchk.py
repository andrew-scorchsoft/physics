from mpmath import iv,mpf
iv.dps=30
from fractions import Fraction as F
import random
def ex(m): # mpf tuple exact
    s,a,e,_=m; return (-1)**s*F(int(a))*F(2)**e
bad=0
for _ in range(20000):
    n=random.getrandbits(random.randint(1,1500))*random.choice([1,-1]); x=iv.mpf(n); lo,hi=x._mpi_
    bad+= not(ex(lo)<=n<=ex(hi))
    d=random.getrandbits(700)|1; y=iv.mpf(n)/d; lo,hi=y._mpi_
    bad+= not(ex(lo)<=F(n,d)<=ex(hi))
print('int conversion bad',bad)
b=mpf(2.436)
for n0 in(300,1500): print(b*mpf(n0)/n0==b, b*mpf(n0)/n0-b)
print('H rounding', [F(a,10000)==ex((mpf(a)/10000)._mpf_) for a in (55181,-39658,9915,-2063,366)])
print('2.436 float vs decimal',float(F(2.436)-F(2436,1000)))
z=iv.mpf([iv.mpf('0.1').a, iv.mpf('0.3').b]); print(z.delta, iv.mpf(0.5) in z)
