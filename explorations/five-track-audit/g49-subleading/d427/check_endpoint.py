"""Exact arithmetic controls for D427. Mathematical models only, not CFT data."""
from fractions import Fraction as F
from math import comb, factorial, isqrt

def beta_integer_half(p, n):
    # B(p,n+1/2)=Gamma(p)/(n+1/2)_p
    denominator = F(1)
    for j in range(p):
        denominator *= F(2*n+1+2*j, 2)
    return F(factorial(p-1), 1) / denominator

for n in range(101):
    s = sum((F(comb(n, 2*j), (2*j+1)*(2*j+3))
             for j in range(n//2+1)), F(0))
    assert s == F(2**(n+1), (n+2)*(n+3))
    assert F((n+2)*(n+3), 2**(n+1))*s == 1

# Exact beta normalization by an independent polynomial substitution:
# B(p,n+1/2)=2 integral_0^1 (1-u^2)^(p-1) u^(2n) du
for n in range(4, 201):
    p = isqrt(n)
    b = beta_integer_half(p,n)
    b2 = 2*sum((F((-1)**j*comb(p-1,j),2*n+2*j+1)
                 for j in range(p)),F(0))
    assert b == b2
    assert beta_integer_half(p+1,n)/b == F(2*p,2*p+2*n+1)
    assert b > 0
print("D427: collision identity 101 cases; radial beta normalization 197 cases.")
