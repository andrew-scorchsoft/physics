"""Checks of the second proof (PROOF.md section 7) and of every example quoted in the README.
Own code: a small truncated ring, and plain dictionaries for exact characters.
   python index_proof.py          (under a minute)
"""
import random, itertools
from math import comb
from collections import Counter
random.seed(11)
# ---------- 1. the ring Z[u,v,s]/(u^2,v^2,s^2): elements are 8 integers indexed by bitmask u=1 v=2 s=4
def rmul(a,b):
    r=[0]*8
    for i in range(8):
        if a[i]:
            for j in range(8):
                if b[j] and not i&j: r[i|j]+=a[i]*b[j]
    return r
def psi(a,m): return [x*m**(2*(i&1)+3*(i>>1&1)+2*(i>>2&1)) for i,x in enumerate(a)]
dualr=lambda a:[-x if i&2 else x for i,x in enumerate(a)]
s2=lambda d:[d,0,0,0,d*(d*d-1)//6,0,0,0]                 # SU(2) weak spin of dimension d
def left(d): return [d,d*(d*d-1)//6,0,0,0,0,0,0]
COL={1:[1]+[0]*7,3:[3,0,1]+[0]*5,-3:[3,0,-1]+[0]*5,8:None}
COL[8]=rmul(COL[3],COL[-3]); COL[8][0]-=1
COL[6]=[(x+y)//2 for x,y in zip(rmul(COL[3],COL[3]),psi(COL[3],2))]
COL[-6]=dualr(COL[6])
def add(*L): return [sum(t) for t in zip(*L)]
def Kr(Z): return add(*[rmul(COL[c],s2(w)) for c,w in Z])
def Vr(V): return add(*[rmul([dr*x for x in left(dl)],Kr(Z)) for dl,dr,Z in V])
def swap(V): return [(dr,dl,[(-c if c not in(1,8) else c,w) for c,w in Z]) for dl,dr,Z in V]
def elems(a,r):       # Lambda^0..r by Newton's identities (exact integers)
    e=[[1]+[0]*7]
    for m in range(1,r+1):
        t=[0]*8
        for i in range(1,m+1):
            q=rmul(e[m-i],psi(a,i)); t=[x+(-1)**(i-1)*y for x,y in zip(t,q)]
        assert all(x%m==0 for x in t); e.append([x//m for x in t])
    return e
def Aodd(n,j,p): return sum((-1)**(i-1)*i**(p-1)*comb(n,j-i) for i in range(1,j+1))
def ring_test():
    F=[(3,2),(-3,1),(-3,1),(1,2),(1,1)]
    assert Kr(F)[6]==1 and Kr(F)[2]==0
    types=[1,3,-3,8,6,-6]; cnt=[0]*4; seen=[Counter(),Counter()]
    for trial in range(4000):
        half=[(2,1),(1,2),(4,1),(1,4),(2,3),(3,2)]
        V=[random.choice(half)+([(random.choice(types),random.choice([1,1,2,2,3])) for _ in range(random.randint(1,3))],) for _ in range(random.randint(1,3))]
        real=trial%2
        if real: V=V+swap(V)
        a=Vr(V); b=Vr(swap(V)); n=a[0]
        assert n%2==0 and a[2]%2==0 and a[4]%2==0 and a[6]%2==0
        if real: assert a==b and a[2]==0 and a[6]==0 and a[4]%4==0
        G=[a,dualr(a)]+([] if real else [b,dualr(b)])
        m=[(random.randrange(len(G)),random.randint(1,4)) for _ in range(random.randint(1,3))]
        full=1; T=[1]+[0]*7
        for g,j in m: T=rmul(T,elems(G[g],j)[j]); full*=comb(n,j)
        A=[0,0]; A7=[0,0]
        for g,j in m:
            o=full//comb(n,j) if comb(n,j) else 0; sg=1 if g%2==0 else -1
            A[g//2]+=sg*Aodd(n,j,3)*o; A7[g//2]+=sg*Aodd(n,j,7)*o
        assert all((x-y)%60==0 for x,y in zip(A,A7))
        if real:
            assert (T[7]-A[0]*a[7])%4==0; seen[1][T[7]%4]+=1
        else:
            assert (T[7]-A[0]*a[7]-A[1]*b[7])%2==0; seen[0][T[7]%2]+=1
    print('1. uvs-coefficient = c A mod 2 (SL(n,C)) and mod 4 (SL(n,R)) in 4000 random cases; values seen',dict(seen[0]),dict(seen[1]))
# --- without the spin rule, SL(n,R): V real, gamma even
def real_nospin():
    ok=0
    for _ in range(1500):
        V=[]
        for _ in range(random.randint(1,3)):
            dl,dr=random.randint(1,3),random.randint(1,3)
            Z=[(random.choice([1,3,-3,8]),random.choice([1,2,3])) for _ in range(random.randint(1,2))]
            if dl==dr:   # (j,j) is a real type, so Z must be real: take Z+dual or real irreps
                Z=Z+[(-c if abs(c)==3 else c,w) for c,w in Z] if random.random()<.5 else [(random.choice([1,8]),random.choice([1,3]))]
                V.append((dl,dr,Z))
            else: V+= [(dl,dr,Z)]+swap([(dl,dr,Z)])
        a=Vr(V); n=a[0]
        if n<4: continue
        assert a==Vr(swap(V)) and a[2]==a[6]==0 and a[4]%2==0
        m=[(random.randrange(2),random.randint(1,4)) for _ in range(random.randint(1,3))]
        if any(j>=n for _,j in m): continue
        G=[a,dualr(a)]; T=[1]+[0]*7; full=1; A=0
        for g,j in m: T=rmul(T,elems(G[g],j)[j]); full*=comb(n,j)
        for g,j in m: A+=(1-2*g)*Aodd(n,j,3)*(full//comb(n,j))
        assert (T[7]-A*a[7])%2==0; ok+=1
    print('2. SL(n,R) without the spin rule: same relation mod 2 in',ok,'random cases')
# ---------- exact characters: weight = (a,b,m1,m2,w,6Y)
T3=[(1,0),(-1,1),(0,-1)]
def Z(c,w,y): return [(p,q,x,y) for p,q in {1:[(0,0)],3:T3,-3:[(-a,-b) for a,b in T3]}[c] for x in range(-(w-1),w,2)]
neg=lambda S:[tuple(-x for x in w) for w in S]
F15=Z(3,2,1)+Z(-3,1,-4)+Z(-3,1,2)+Z(1,2,-3)+Z(1,1,6); ONE=Z(1,1,0); F16=F15+ONE
FIVE=Z(-3,1,2)+Z(1,2,-3)   # 5bar
def ch(V): return Counter((a,b)+z for dl,dr,S in V for z in S for a in range(-(dl-1),dl,2) for b in range(-(dr-1),dr,2))
def mul(P,Q):
    R=Counter()
    for a,x in P.items():
        for b,y in Q.items(): R[tuple(map(int.__add__,a,b))]+=x*y
    return R
st=lambda P:Counter({tuple(-x for x in k):v for k,v in P.items()})
bar=lambda P:Counter({(k[1],k[0])+tuple(-x for x in k[2:]):v for k,v in P.items()})
def ad(P,m): return Counter({tuple(m*x for x in k):v for k,v in P.items()})
def lc(*t):
    R=Counter()
    for c,P in t:
        for k,v in P.items(): R[k]+=c*v
    return R
def div(P,m): assert all(v%m==0 for v in P.values()); return Counter({k:v//m for k,v in P.items()})
S2=lambda P:div(lc((1,mul(P,P)),(1,ad(P,2))),2); L2=lambda P:div(lc((1,mul(P,P)),(-1,ad(P,2))),2)
L3=lambda P:div(lc((1,mul(mul(P,P),P)),(-3,mul(ad(P,2),P)),(2,ad(P,3))),6)
def families(T):      # T must be the full real character (fields plus conjugates)
    assert lc((1,T),(-1,bar(T)))==Counter() or not any(lc((1,T),(-1,bar(T))).values())
    D=lc((1,T),(-1,st(T))); E=Counter()
    for z in F15:
        for sg,y in ((1,z),(-1,tuple(-x for x in z))):
            for e in (1,-1): E[(e,0)+y]+=sg; E[(0,e)+y]-=sg
    N=D[(1,0)+F15[0]]
    assert all(D[k]==N*E[k] for k in set(D)|set(E)),'not clean'
    return N
cplx=lambda P:lc((1,P),(1,bar(P)))
def examples():
    V=ch([(2,1,F16+2*neg(F16)+11*ONE),(1,2,12*ONE)]); n=sum(V.values()); assert n==142
    T=lc((2,cplx(st(V))),(12,cplx(S2(V))),(24,cplx(st(L2(V)))),(11,mul(V,bar(V))))
    print('3. SL(142,C): N =',families(T),' cubic index',-2+12*(n+4)-24*(n-4)+11*n)
    V=ch([(2,1,F16)]); n=32
    print('   SL(32,C) 4V+L2V+(V Vbar)*: N =',families(lc((4,cplx(V)),(1,cplx(L2(V))),(1,st(mul(V,bar(V)))))),' cubic index',4+28-32)
    V=ch([(2,1,F16),(1,2,Z(1,3,0))])
    print('   SL(38,C) 34V+L2V*: N =',families(lc((34,cplx(V)),(1,cplx(st(L2(V)))))),' cubic index',34-34)
    V=ch([(2,1,F16),(1,2,neg(F16))]); assert V==bar(V)
    print('   SL(64,R) 60V+L2V*: N =',families(lc((60,V),(1,st(L2(V))))),' cubic index',60-60)
    F5=neg(FIVE); V=ch([(2,1,ONE),(1,1,F5)])
    print('   SL(7,C) V+L2V*+L3V (no spin rule): N =',families(cplx(lc((1,V),(1,st(L2(V))),(1,L3(V))))),' cubic index',1-3+2)
ring_test(); real_nospin(); examples()
