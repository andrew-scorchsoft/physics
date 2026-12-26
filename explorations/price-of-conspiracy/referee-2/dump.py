# writes, for each n: number of bases, then per basis, per outcome, the signs over all 4^n-1 Paulis as (index,sign) lists
import sys
from stab import *
n=int(sys.argv[1]); L=isotropic(n,n)
print(4**n,len(L),2**n)
for S in L:
    P=sorted(S-{0}); print(*P)
    for s in characters(S,n): print(*[s[p] for p in P])
