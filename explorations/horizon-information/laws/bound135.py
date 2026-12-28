"""Rational lower sum for the all-time comparison. No evolution grid."""
from fractions import Fraction as Q

a, b = Q(139,10**5), Q(22,10**4)
H = Q(6,5)
d = Q(1,10)
K = Q(9,5)
assert a > Q(3,10)*b/(K-H)
# x = 1/y, so the weight after extracting x^4 is decreasing.
s = Q()
for i in range(1,101):
    x = Q(i,100)/K
    u = Q(i-1,100)/K
    s += (x**5-u**5)/20 * (1-H*x) * (a-Q(3,10)*b*x/(1-H*x))**2
linear = d**5 * Q(11,57344) * Q(9,1000)**2
print('linear <=',float(linear), 'coupled >=',float(d**3*s))
assert linear < Q(16,10**14) and d**3*s > Q(6,10**13)
