"""Exact relative neutral-D3 projector and preserved Ward D-term diagnostic."""
import sympy as s
from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict
I=s.I
X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-I],[I,0]]);Z=s.diag(1,-1)
eye=s.eye(2)
def kp(*args):return s.kronecker_product(*args)
g=[]
for j in range(5):
    for p in (X,Y):g.append(kp(*([Z]*j+[p]+[eye]*(4-j))))
g[0]=I*g[0]
assert all(g[j]**2==(-1 if j==0 else 1)*s.eye(32) for j in range(10))
chi=s.eye(32)
for G in g:chi=chi*G
assert chi**2==s.eye(32)
P3=kp(g[0]*g[1]*g[2]*g[3],I*Y)
Pw=kp(g[0]*g[9],Z)
Pk=kp(g[0]*g[9],eye)
Pd=kp(g[0]*g[9],X)
C=kp(chi,eye)
assert all(P**2==s.eye(64) and P*C==C*P for P in [P3,Pw,Pk,Pd])
assert P3*Pw==Pw*P3 and P3*Pd==Pd*P3
assert P3*Pk==-Pk*P3
assert Pw*Pk==Pk*Pw
Q=(s.eye(64)+C)*(s.eye(64)+P3)/4
assert Q.trace()==16 and Q*Pk*Q==s.zeros(64)
assert ((s.eye(64)+Pw)*Q/2).trace()==8
assert ((s.eye(64)-Pw)*Q/2).trace()==8
print('D3 IIB chiral neutral preserved subspace 16 = 8+8 winding eigenspaces, transverse KK projection zero')
# Clifford Fock supertrace.
for k in range(9):
    tr=sum((-1)**i.bit_count() for i in range(256) if i&((1<<k)-1)==((1<<k)-1))
    assert tr==(1 if k==8 else 0)
assert sum((-1)**i.bit_count() for i in [0,255])==2
print('relative long Str of fewer than 8 distinct occupied-mode projectors vanishes; full/top and vacuum+top nonzero')

# External D-term exact p8 polynomial: R764 SU4-invariant little-group seed P.
def wedge(p,q):
    d=defaultdict(F)
    for a,x in p.items():
        for b,y in q.items():
            if a&b:continue
            t=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            d[a|b]+=(-1)**t*x*y
    return {m:c for m,c in d.items() if c}
def add(*ps):
    q=defaultdict(F)
    for p in ps:
        for k,v in p.items():q[k]+=v
    return {k:v for k,v in q.items() if v}
def B(tl,i,j):
    out=defaultdict(F)
    for p in permutations(range(4)):
        sign=(-1)**sum(p[a]>p[b] for a in range(4) for b in range(a+1,4))
        w={0:F(sign)}
        for k,leg in enumerate([i,i,j,j]):
            t=tl[leg]
            w=wedge(w,{1<<p[k]:t[0],1<<(4+p[k]):t[1]})
        for mask,v in w.items():out[mask]+=v
    return out
def det(a,b):return a[0]*b[1]-a[1]*b[0]
for a,b,c,d in [(1,0,0,1),(1,1,2,3),(2,-1,3,-4),(-3,2,1,4)]:
    # λ1,2 basis, λ3=(a,b), λ4=(c,d); tilde3,4 basis. Solve Σλtilde=0.
    l=[(1,0),(0,1),(a,b),(c,d)]
    tl=[(-a,-c),(-b,-d),(1,0),(0,1)]
    terms=[wedge(B(tl,i,j),B(tl,k,h)).get(255,F(0)) for i,j,k,h in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]]
    inv=[det(l[0],l[j])*det(tl[0],tl[j]) for j in [1,2,3]]
    assert sum(inv)==0
    # δ8Q coefficient for θ1^4 θ2^4; det λ1 λ2=1 fixed.
    assert sum(terms)==384*det(tl[2],tl[3])**2*sum(x*x for x in inv)
    print('exact external D-term p8 component',terms,'sum',sum(terms),'s,t,u',inv)
print('four-open helicity coefficient =384 <12>²[34]²(s²+t²+u²) in seed convention')
a,b,c,d=s.symbols('a b c d')
l=[(1,0),(0,1),(a,b),(c,d)];tl=[(-a,-c),(-b,-d),(1,0),(0,1)]
terms=[wedge(B(tl,i,j),B(tl,k,h)).get(255,0) for i,j,k,h in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]]
inv=[det(l[0],l[j])*det(tl[0],tl[j]) for j in [1,2,3]]
assert s.expand(sum(terms)-384*sum(x*x for x in inv))==0
print('symbolic generic spinor chart identity checked, not just samples')
# On pair End(W), graded adjoint actions model total preserved Ward operators
# at exact forward momentum. Test all-soft open scalar untraced obstruction.
from collections import defaultdict
def act(T,k,create,parity):
    out=defaultdict(int); bit=1<<k
    for (i,j),v in T.items():
        # left a(create) acts on i
        if bool(i&bit)!=create:
            out[(i^bit,j)]+=v*(-1)**((i&(bit-1)).bit_count())
        # right a(create): action from column j^bit into j
        if bool(j&bit)==create:
            out[(i,j^bit)]-=(-1)**parity*v*(-1)**((j&(bit-1)).bit_count())
    return {k:v for k,v in out.items() if v}
def strace(T):return sum((-1)**i.bit_count()*v for (i,j),v in T.items() if i==j)
T={(0,0):1,(255,255):1};parity=0
assert strace(T)==2
for k in range(8):
    for create in [True,False]:
        T=act(T,k,create,parity);parity^=1
        assert strace(T)==0
assert set(T)=={(j,j) for j in range(256)} and set(T.values())=={2}
print('untraced all-16 internal graded adjoints on vacuum+top projector give 2*I; zero all-soft open scalars violate isolated shift-invariant seed')
# Verify adjoint supertrace projector on every matrix unit for 1..4 modes.
for n in range(1,5):
    for i in range(1<<n):
        for j in range(1<<n):
            T={(i,j):1};parity=(i.bit_count()+j.bit_count())%2
            for k in range(n):
                for create in [True,False]:
                    T=act(T,k,create,parity);parity^=1
            expect={(r,r):(-1)**i.bit_count() for r in range(1<<n)} if i==j else {}
            assert T==expect,(n,i,j)
print('top graded-adjoint product = supertrace times identity, exact every matrix unit through four modes; factorwise proof extends to eight')
# Contracting homotopy exact at small Clifford realization with crossed dual:
# q_left and q_right graded adjoint actions represent opposite anticommutators.
# H_i is opposite creation/annihilation on the left; {ad_q,H_j}=δij.
def left(T,k,create):
    bit=1<<k; out=defaultdict(int)
    for (i,j),v in T.items():
        if bool(i&bit)!=create:
            out[(i^bit,j)]+=v*(-1)**((i&(bit-1)).bit_count())
    return dict(out)
for n in range(1,6):
    # identity is the common annihilated amplitude in this toy model.
    A={(i,i):1 for i in range(1<<n)}
    T=A;parity=0
    charges=[(k,c) for k in range(n) for c in [True,False]]
    for k,c in charges:
        # Apply H_1 first, then H_2, ..., H_2n.
        T=left(T,k,not c);parity^=1
    for k,c in reversed(charges):
        T=act(T,k,c,parity);parity^=1
    assert T==A,(n,T)
print('fixed-long contracting homotopy identity on crossed-pair invariant checked through five Clifford modes')
