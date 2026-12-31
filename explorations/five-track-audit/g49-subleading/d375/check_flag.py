"""D375. Equivariant dimension before and after the S4 and helicity projections."""
from itertools import combinations, permutations, product
from functools import lru_cache
from math import prod, factorial
from fractions import Fraction as F
from collections import Counter

classes = [(1,1,1,1),(2,1,1),(2,2),(3,1),(4,)]
def trace(m,cycles):
    # GL6 partition after adding m-4 to each of six entries, last two zero.
    part = (2*m-4,2*m-4,m, m-4)
    mult = (m-2,)*len(cycles)+(m,m-4)
    lengths = cycles+(1,1)
    @lru_cache(None)
    def count(degrees,target):
        if len(degrees)==1:
            return int(sum(n*c for n,c in zip(target,lengths))==degrees[0])
        return sum(count(degrees[1:],tuple(t-k for t,k in zip(target,powers)))
                   for powers in product(*(range(1+min(t,degrees[0]//c)) for t,c in zip(target,lengths)))
                   if sum(n*c for n,c in zip(powers,lengths))==degrees[0])
    total=0
    for p in permutations(range(4)):
        ds=sorted(part[i]-i+p[i] for i in range(4))
        if ds[0]>=0:
            sign=(-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
            total+=sign*count(tuple(ds),mult)
    return total*(-1)**((m-4)*(4-len(cycles)))

def dimension(m):
    lam=(m,m,4,0,4-m,4-m)
    dim=prod(F(lam[i]-lam[j]+j-i,j-i) for i,j in combinations(range(6),2))
    traces=[trace(m,cyc) for cyc in classes]
    d=sum(F(t,prod(a**b*factorial(b) for a,b in Counter(cyc).items()))
          for t,cyc in zip(traces,classes))
    print('p',2*m,'GL6',dim,'traces',traces,'S4 invariant',d)
    return d

if __name__=='__main__':
    for m in (4,5):
        assert dimension(m)=={4:1,5:3}[m]
