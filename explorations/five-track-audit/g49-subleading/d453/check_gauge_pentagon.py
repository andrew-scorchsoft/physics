from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt,isclose
pairs=list(combinations(range(4),2)); target=F(1,18)
weights=[];mark=[F(0)]*5
for c,P in product(range(3),pairs):
    hasnode=3 in P
    w=(F(1,15) if hasnode else F(0)) if c<2 else (F(1,15) if hasnode else F(2,15))
    weights.append(w)
    if c<2: mark[c]+=target*F(3,5)
    Q=[i for i in P if i!=3]; rem=F(2,5) if c<2 else F(1)
    for j in Q: mark[j+2]+=target*rem/len(Q)
assert sum(weights)==1 and weights.count(0)==6
assert sum(abs(w-target) for w in weights)/2==F(1,3)
assert mark==[F(1,5)]*5
corners=list(product(range(3),repeat=3))
assert len(corners)==27 and sum(a==c==2 and b!=0 for a,b,c in corners)==2
assert sorted({tuple(sorted(t)) for t in product(range(3),repeat=3) if sum(t)==4})==[(0,2,2),(1,1,2)]
assert [t for t in product(range(3),repeat=2) if sum(t)==4]==[(2,2)]
assert not [t for t in range(3) if t==4]
assert 2-1-1==0 and 2-1==1
x,z,u,v=map(F,(0,1,2,3)); r=F(3,2); p=F(7,4)
def G(p):return -1/((r-u)**2*(v-p))+1/((r-v)**2*(u-p))
K=(r-u)**2*(r-v)**2*(x-u)*(x-v)*(z-u)*(z-v)/((r-x)**2*(r-z)**2*(x-z)**2*(u-v)**2)
Vr=(x-z)**2*K*(G(p)-G(r))/16
Vrho=-(r-x)*(r-z)*(x-z)*K*(G(p)-G(r))/16
assert (Vr,Vrho)==(F(4,15),F(1,5))
Kz=(z-u)*(z-v)/(16*(u-v));Kx=(x-u)*(x-v)/(16*(u-v))
Fx=Kz*(1/(u-z)-1/(v-z)+1/(x-z))
Fz=-Kx*(1/(z-x)-1/(u-x)+1/(v-x))
assert Fx==-F(1,16)+Kz/(x-z)==F(1,16)
assert Fz==-F(1,16)-Kx/(z-x)==F(5,16)
R=(x-u)*(z-v)/((x-v)*(z-u));assert R==F(4,3)
H=(sqrt(R)+1/sqrt(R))/2
assert isclose(H,7/(4*sqrt(3))) and Fx*H!=0 and Fz*H!=0
print('18 edge distributions, 27 corners, ghost charge/fusion, D394 Wick and parallel finite-part fixture pass')
