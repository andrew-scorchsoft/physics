"""Independent coefficient integration and manifestly signed transform."""
import math
import mpmath as mp
from fractions import Fraction as Q
mp.mp.dps=45
for N,M in [(1,1),(2,3),(5,2),(3,5)]:
    poly=[Q((-1)**j*math.comb(N+M,M-j),math.factorial(j)) for j in range(M+1)]
    for k in range(-1,M+3):
        exact=sum(coef*Q(math.factorial(N+k+j),math.factorial(N-1))
                  for j,coef in enumerate(poly))
        predicted=Q(math.factorial(N+k),math.factorial(N-1)*math.factorial(M))
        for i in range(M):
            predicted*=(-k+i)
        assert exact==predicted, (N,M,k,exact,predicted)
    for t in [mp.mpf('.0001'),mp.mpf('.2'),mp.mpf('1'),mp.mpf('10')]:
        signed=mp.quad(lambda u:u**N*mp.exp(-u)*sum(mp.mpf(a.numerator)/a.denominator*u**j
                    for j,a in enumerate(poly))/(u+t)/mp.factorial(N-1),[0,t,1,mp.inf] if t<1 else [0,1,t,mp.inf])
        positive=mp.quad(lambda u:u**(N+M)*mp.exp(-u)/(u+t)**(M+1)
                         /mp.factorial(N-1),[0,t,1,mp.inf] if t<1 else [0,1,t,mp.inf])
        assert abs(signed-positive)<mp.mpf('1e-28'), (N,M,t,signed,positive)
        assert 0<positive<1
        assert positive<=mp.factorial(N+M)/mp.factorial(N-1)/t**(M+1)
print("PASS: independent exact moments and manifest positive moving transforms")
