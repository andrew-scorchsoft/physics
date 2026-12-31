#!/usr/bin/env python3
"""Independent arithmetic check; not a physical integration-cycle proof."""
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

@lru_cache(None)
def parts(n, maxpart):
    if n == 0:
        return ((),)
    return tuple((j,) + p for j in range(1, min(n, maxpart)+1)
                 for p in parts(n-j, j))

def sigma1(j):
    return sum(d for d in range(1,j+1) if j % d == 0)

def weight(lam, e1, e2, m):
    ans = Q(1)
    for i, row in enumerate(lam):
        for j in range(row):
            arm = row - j - 1
            leg = sum(r>j for r in lam[i+1:])
            # Tangent eigenweights; mass twists the equivariant Euler numerator.
            a = e1*(leg+1)-e2*arm
            b = e2*(arm+1)-e1*leg
            ans *= Q(a-m,a)*Q(b-m,b)
    return ans

def product_coeffs(c,N):
    """Derived independently by logarithmic differentiation of Euler product."""
    f = [Q(1)]
    for k in range(1,N+1):
        f.append(c*sum(sigma1(j)*f[k-j] for j in range(1,k+1))/k)
    return f

# No coincident tangent denominator for these generic charges up to k=10.
for e1,e2,m in [(11,17,1),(11,17,13),(-2,3,-1),(-2,3,4),(11,17,0)]:
    c=Q((e1-m)*(e2-m),e1*e2)
    vals = product_coeffs(c,10)
    for k in range(1,11):
        assert vals[k] == sum(weight(p,e1,e2,m) for p in parts(k,k))
    print('direct fixed-point sum = product recurrence, through k=10:', (e1,e2,m), 'c=', c)

# Divide polynomial by c exactly to obtain regulator-centred coefficient.
# poly[k] indexed by c degree.  F_0=1.  Use recurrence with independent partition count.
poly = [[Q(1)]]
for k in range(1,11):
    co = [Q(0)]*(k+1)
    for j in range(1,k+1):
        for d, p in enumerate(poly[k-j]):
            co[d+1] += Q(sigma1(j),k)*p
    assert co[0]==0 and co[1]==Q(sigma1(k),k)
    assert sum(co)==len(parts(k,k))
    assert all(x>0 for x in co[1:])
    poly.append(co)
    if k <= 6:
        print('k=', k, 'p(k)/k=',Q(len(parts(k,k)),k), 'p(k)=',len(parts(k,k)), 'sigma_-1=',co[1], 'F_k(c)/c coeffs=', list(map(str,co[1:])))
print('Both endpoint values and strict positivity checked through k=10')
