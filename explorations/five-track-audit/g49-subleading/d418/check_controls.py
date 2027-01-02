from collections import defaultdict
from fractions import Fraction as F
from math import factorial
# External operators: a are multiplication, b can be multiplication or differentiation.
def op(A,i,w):
    B=defaultdict(int)
    for m,v in A.items():
        if bool((m>>i)&1)==w: continue
        s=(-1)**(m&((1<<i)-1)).bit_count()
        B[m^(1<<i)]+=s*v
    return dict(B)
for b_wedge in (True,False):
    A={15|(0 if b_wedge else 0xf000):1}
    for n in range(10):
        trace={m:v for m,v in A.items() if (m&255)==240 and v}
        if n==8:
            assert trace=={0xfff0 if b_wedge else 0x0ff0:factorial(8)}
        else: assert not trace
        M=defaultdict(int)
        for i in range(4):
            for k,v in op(op(A,i,False),8+i,True).items(): M[k]+=v
            for k,v in op(op(A,12+i,b_wedge),4+i,True).items(): M[k]-=v
        A={m:v for m,v in M.items() if v}
print('PASS strict-forward Clifford extraction: first trace at eighth order')
# Four-null fixture of published pair-reference mismatch.
from itertools import combinations
p=[(1,1,0),(1,-1,0),(-1,0,1),(-1,0,-1)]
ell=[(F(-1,2*v[0]),F(v[1],2*v[0]**2),F(v[2],2*v[0]**2)) for v in p]
dot=lambda a,b:-a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
assert all(dot(k,k)==0 and dot(e,e)==0 and dot(k,e)==1 for k,e in zip(p,ell))
assert all(sum(k[i] for k in p)==0 for i in range(3))
c=[dot(ell[i],p[j])+dot(ell[j],p[i]) for i,j in combinations(range(4),2)]
b10=[4+v for v in c];b12=[4+v/2 for v in c]
assert sum(b10)==20 and sum(b12)==22
assert -sum(b10)/128==F(-5,32) and -sum(b12)/128==F(-11,64)
print('PASS independent paper 6.10 vs 6.12 fixture',b10,b12)
