"""D394: exact count, leading lifted saturation, Hopf projection, soft-slot bounds."""
from itertools import product
from fractions import Fraction as Q
from math import comb
import sympy as s

def cols(X,j):
    for w,c,m,l,x in product(range(9),repeat=5):
        if 2*(w+c)+3*(m+l)+4*x != 8*X-4*j+4: continue
        if (w+m)%2 or (m+l)%2 or (m-l+2*c)%4: continue
        if X==1 and j and w+m<2: continue
        yield w,c,m,l,x
counts={(1,0):(22,18),(1,1):(5,4),(1,2):(1,1),(1,3):(0,0),
        (0,0):(3,3),(0,1):(1,1),(0,2):(0,0)}
for (X,j),(a,b) in counts.items():
    allc=list(cols(X,j)); live=[i for i in allc if i[2]<=i[3]]
    assert (len(allc),len(live))==(a,b)
    for w,c,m,l,x in live:
        W=w+16-l-2*j; C=Q(c)+Q(l-m,2)
        assert (l-m)%2==0 and W>0 and C>=0
        assert Q(C-W,2)<=-5
        assert 3+C/2>=3
print('exact grade census, retained endpoint envelope',counts)

def mul(A,B):
    C={}
    for a,x in A.items():
        for b,y in B.items():
            if a&b: continue
            sign=(-1)**sum((b&((1<<i)-1)).bit_count()
                            for i in range(16) if a>>i&1)
            C[a|b]=C.get(a|b,0)+sign*x*y
    return {k:v for k,v in C.items() if v}
def mon(ix):
    a={0:1}
    for i in ix:a=mul(a,{1<<i:1})
    return a
# Representative invertible leading Yukawa basis; mass block between four mu pairs.
f={0:1}; top=(1<<16)-1
for i in range(8):
    f=mul(f,{0:1,**mon([i,8+i])})
for i in range(4):
    m=mon([i,4+i]); f=mul(f,{0:1,**m})
assert abs(f[top])==1
for idx in ([0,1],[0,4],[0,1,2,3],[0,4,8,12,9,13]):
    nmu=sum(i<8 for i in idx); nlam=len(idx)-nmu
    if nmu>nlam:assert mul(mon(idx),f).get(top,0)==0
assert abs(mul(mon([0,8]),f)[top])==1
assert abs(mul(mon([8,12]),f)[top])==1
print('lifted odd exterior witnesses pass')

# Hopf parity from exact sphere moment formula.
def moment(p):
    if any(i%2 for i in p):return Q(0)
    n=sum(p)//2
    num=1;den=1
    for a in p:
        for i in range(1,a,2):num*=i
    for i in range(1,2*n+2,2):den*=i
    return Q(num,den)
for ix in product(range(3), repeat=3):
    assert moment([ix.count(i) for i in range(3)])==0
for i,j in product(range(3),repeat=2):
    assert moment([int(k==i)+int(k==j) for k in range(3)])==Q(int(i==j),3)
print('Hopf odd projection exact; singlet average 1/3')

# Four complex null momenta factorised into two-component spinors, total zero.
L=[s.Matrix([1,0]),s.Matrix([0,1]),s.Matrix([1,1]),s.Matrix([1,-1])]
T=[s.Matrix([-1,-2]),s.Matrix([-1,2]),s.Matrix([1,0]),s.Matrix([0,2])]
# Solve T1,T2 exactly from chosen remaining spinors.
T[0]=-(L[2][0]*T[2]+L[3][0]*T[3])
T[1]=-(L[2][1]*T[2]+L[3][1]*T[3])
assert sum((l*t.T for l,t in zip(L,T)),s.zeros(2))==s.zeros(2)
br=lambda u,v:s.det(s.Matrix.hstack(u,v))
raw=(br(L[0],L[1])*br(T[0],T[1]))**2*br(L[0],L[1])**2*br(T[2],T[3])**2
assert raw != 0
print('raw theta8 p8 contact fixture nonzero',raw)

# LSWY B1,1 singleton exponent classification.
for r,e in zip(range(2,7),[1,1,1,2,3]):
    for b in {r,8-r}:
        o=6-b
        assert 0<=o<=4
        d={0:1,1:Q(1,2),2:0,3:Q(1,2),4:1}[4-o]
        assert Q(r,2)+1-2+d==e
for r in [0,1,7,8]:
    assert all(not 0<=6-b<=4 for b in {r,8-r})

# Four SU4 wedge factors: choose 0,1,2 soft slots. Per factor cost
# one power except the one-soft factor, costing a half.
for b in range(9):
    costs=[sum(Q(1,2) if x==1 else Q(1) for x in slots)
           for slots in product(range(3),repeat=4) if sum(slots)==b]
    assert min(costs)==4-Q(min(b,8-b),2)
    assert Q(b,2)+min(costs)-2-1>=1
# Near opposite hard cut k and -k-q: choose both angle and square O(t).
t=s.symbols('t',positive=True)
a=s.Matrix([1,0]); A=s.Matrix([1,0])
b=s.Matrix([1,2*t]); B=s.Matrix([1,3*t])
qm=b*B.T-a*A.T
assert br(a,b)==2*t and br(A,B)==3*t and qm.det()==-6*t*t
print('B1,1 and moving open soft-slot bounds pass')
