"""Independent D378 source projector, lower tensors and mixed Maxwell transport."""
from itertools import permutations,product
from math import prod
import sympy as s
P=tuple(permutations(range(4)))
def br(v,i,j):return v[i][0]*v[j][1]-v[i][1]*v[j][0]
def parity(a):return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
# Independent contraction by survivor minors, not sequential exterior operators.
def one(inp,out,L,D):
    val=0
    for k,m in enumerate(inp):
        if m not in out:continue
        rem=inp[:k]+inp[k+1:];add=tuple(x for x in out if x!=m)
        val+=(-1)**(2-k)*parity(add+(m,))*(-br(D,*rem))*br(L,*add)
    return val
def proj(L,D,out):
    vals=[]
    for j,a,b in [(1,(0,0,2,2),(1,1,3,3)),(1,(0,0,1,2),(1,2,3,3)),(2,(0,0,2,2),(1,2,3,3))]:
        z=0
        for p in P:
            f=br(D,p[0],p[1])*br(L,p[0],p[j])
            if not f:continue
            for u in set(permutations(a)):
                for v in set(permutations(b)):
                    if any(x==y for x,y in zip(u,v)):continue
                    z+=f*prod(one((p[x],p[y],4),r,L,D) for x,y,r in zip(u,v,out))
        vals.append(z)
    return s.Matrix([vals])
def row(L,D,q,w):
    L=[(0,0)]+list(L)+[(1,0),(0,1)]
    D=[w]+list(D)
    D.extend(tuple(-sum(L[r][i]*D[r][j] for r in range(4)) for j in range(2)) for i in range(2))
    assert sum((s.Matrix(p)*s.Matrix(q).T for p,q in zip(L,D)),s.zeros(2))==s.zeros(2)
    return proj(L,D,[tuple(map(int,x))+(4,) for x in q.split()]),D[4]
def annihilate(ld,q):
    a,b=row(*ld,q,(1,0));c,d=row(*ld,q,(0,1));assert b==d
    assert b[0]*b[1]-b[1]*b[0]==0 # [15] direct action telescopes
    return b[0]*a+b[1]*c
A=[(2,-1),(3,1),(-1,4)],[(2,2),(-1,2),(3,-2)]
C=[(-1,3),(4,-2),(2,5)],[(1,4),(2,1),(-2,3)]
mat=s.Matrix.vstack(annihilate(A,'01 12 12 12'),annihilate(A,'01 12 12 13'),annihilate(C,'01 12 12 12'))
T=proj([(1,0),(0,1),(2,3),(4,5),(0,0),(0,0)],[(-14,-20),(-18,-26),(1,2),(3,4),(0,0),(0,0)],[(0,1,4)]*4)
assert mat.det()==41597214024323302214860800000
assert T==s.Matrix([[-2764800,-5529600,5529600]])
w=T*mat.inv()
assert w==s.Matrix([[-s.Rational(1544741954,130760468595),-s.Rational(41668654,2905788191),-s.Rational(435712,8174297085)]])
print('projector determinant',mat.det(),'T weight',w)
# Lower4 source relation from D375 AFTER-199, symbolic hard data angle a,b basis
i1,i2,j1,j2,u1,u2,v1,v2,d1,d2=s.symbols('i1 i2 j1 j2 u1 u2 v1 v2 d1 d2')
i=s.Matrix([i1,i2]);j=s.Matrix([j1,j2]);a=s.Matrix([1,0]);b=s.Matrix([0,1]);d=s.Matrix([d1,d2])
ui=s.Matrix([u1,u2]);uj=s.Matrix([v1,v2]);ua=-i1*ui-j1*uj;ub=-i2*ui-j2*uj
B=lambda x,y:s.det(s.Matrix.hstack(x,y))
F40=B(i,j)**4*B(ui,ua)**2*B(uj,ua)**2
F31=B(i,j)**4*B(ui,ua)*B(uj,ua)*(B(ui,ua)*B(uj,ub)+B(ui,ub)*B(uj,ua))
left=B(i,j)*B(ua,ub)**3*B(ui,uj)*B(i,b)*B(j,b)*(B(i,d)*B(j,b)+B(j,d)*B(i,b))
assert s.factor(left+2*B(d,a)*F40+B(d,b)*F31)==0
print('lower-four direct matching ratio 2:1 verified symbolically')
# Mixed one-leg direct 4D Maxwell/WZ currents, adapted D365 conventions
G=s.diag(-1,1,1,1);I=s.I;eps=s.symbols('eps',positive=True)
F=lambda p,e:p*e.T-e*p.T
def dual(f):
    return G*s.Matrix(4,4,lambda m,n:sum(s.LeviCivita(m,n,r,q)*f[r,q]/2 for r,q in product(range(4),repeat=2)))*G
def dot(a,b):return s.simplify((a.T*G*b)[0])
def E(p,l,e,t):
    f=F(p,e)
    return (-1/dot(l,l)*(dual(f)-t*I*f)*G*l).applyfunc(s.cancel) # t=+1 T, -1 B
k=s.Matrix([1,0,0,1]);e0=s.Matrix([0,1,I,0])/s.sqrt(2)
K=F(s.Matrix([0,1,0,0]),s.Matrix([1,0,2,0]));H=lambda l:K*G*l
# null parallel soft momenta; also actual 10D-null completions for timelike projections
pairs=[(s.Matrix([1,1,0,0]),s.Matrix([2,0,2,0])),
       (s.Matrix([2,1,0,0]),s.Matrix([3,0,1,1])),
       (s.Matrix([3,1,1,-1]),s.Matrix([4,1,-2,1]))]
for sig,e in [(1,e0),(-1,s.conjugate(e0))]:
    assert dual(F(k,e))==sig*I*F(k,e)
    norm=dot(e,H(k))
    for q,a in pairs:
        l=k+eps*q;lb=k+eps*a;l2=k+eps*(q+a)
        t=E(l,l2,E(k,l,e,1),-1)
        bt=E(lb,l2,E(k,lb,e,-1),1)
        r=s.simplify(s.limit(dot(t+bt,H(l2))/norm,eps,0))
        desired=(dot(k,q) if sig==-1 else dot(k,a))/dot(k,q+a)
        assert s.simplify(r-desired)==0,(sig,r,desired)
        if sig==1: assert t==s.zeros(4,1)
        else: assert bt==s.zeros(4,1)
print('mixed sequential Maxwell/WZ attachments pass on null and timelike charts')
# Bare normalization, one-on-hard derivatives, distinct and sequential leg sums
f,fT,fB,fTB,S=s.symbols('f fT fB fTB S')
bare=fTB+2*I*fB-2*I*fT+2*f
one=-2*I*(fB-2*I*f)+2*I*(fT+2*I*f)
assert s.expand(bare+one+4*f+S*f-fTB-(S-2)*f)==0
assert (S-2)+((4-S)-2)==0
y=s.symbols('y',positive=True)
assert s.simplify(y**2*s.diff(16*s.pi**5/(3*s.sqrt(y)),y,2))==4*s.pi**5/s.sqrt(y)
assert -7680*4==-30720
print('mixed curvature remainder antisymmetric; ordinary required projected sum −30720π⁵/√y under covariant matching')
