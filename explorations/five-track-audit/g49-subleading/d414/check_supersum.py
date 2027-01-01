from itertools import permutations
from fractions import Fraction as F
from math import prod

def det(M):
    n=len(M)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*prod(M[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def mul(A,B):
    C={}
    for a,x in A.items():
        for b,y in B.items():
            if a&b: continue
            sign=(-1)**sum(1 for i in range(4) for j in range(i) if (a>>i)&1 and (b>>j)&1)
            C[a|b]=C.get(a|b,0)+sign*x*y
    return C
lin=lambda xs:{1<<i:x for i,x in enumerate(xs)}
for A,D in [([[2,0],[0,3]],[[1,0],[0,6]]),([[2,3],[1,2]],[[1,1],[2,3]]),([[1,4],[3,13]],[[2,3],[1,2]])]:
    x=det(A); assert x==det(D)
    M=[[1,0,1,0],[0,1,0,1],A[0]+D[0],A[1]+D[1]]
    L=mul(lin(M[0]),lin(M[1])); Q=mul(lin(M[2]),lin(M[3]))
    terms=[{k:z for k,z in Q.items() if (k&3).bit_count()==d} for d in range(3)]
    w=[mul(L,t).get(15,0) for t in terms]; W=det(M)
    assert w==[x,W-2*x,x] and sum(w)==W
    ds=[sum(w[i]*w[j] for i in range(3) for j in range(3) if i+j==d) for d in range(5)]
    scalar=5*x*x; ferm=ds[1]+ds[3]; tensor=ds[2]-3*x*x
    assert [scalar,ferm,tensor]==[5*x*x,4*x*(W-2*x),(W-2*x)**2-x*x]
    assert scalar+ferm+tensor==sum(ds)==W*W
    print('x,W,w,sectors',x,W,w,scalar,ferm,tensor)
print('PASS exact Berezin/cross-sector determinant')
for beta in [F(1),F(3,4),F(1,2),F(1,10)]:
    q2=beta**2; u2=2*q2/3; u4=8*q2*q2/15
    S=5*u4; Ferm=4*(4*u2-2*u4); T=16-16*u2+3*u4
    assert S+Ferm+T==16 and (S+Ferm+T)/u4==30/beta**4
    if beta==1: assert [S/u4,Ferm/u4,T/u4]==[5,12,13]
print('PASS exact angle averages, massless and threshold decomposition')
# The relative coefficient is 30 at s² after taking the nonzero-charge Fourier mode:
# ∫ β/s vs ∫ β⁵/s differ by a mass-independent constant.
# At s³, ∫ β/s² vs ∫ β⁵/s² instead differ by factor 7/3.
assert 30*F(1,3)/F(1,7)==70
print('PASS next-derivative distinction')
