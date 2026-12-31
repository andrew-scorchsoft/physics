"""D382 enhanced parallel mixed graviton prediction; not a calculated physical coefficient."""
from pathlib import Path
import runpy
import itertools
import sympy as s
from fractions import Fraction

basis=runpy.run_path(str(Path(__file__).resolve().parents[1]/"d375"/"check_soft8.py"))
seed=basis["seed"]; amplitude=basis["amplitude"]; variable=basis["variable"]; bracket=basis["bracket"]; complete=basis["complete"]

# Independent per-flavour exterior determinant: two left contractions then
# two left multiplications, for an input triple i,j,a and any output triple.
# A common orientation sign fourth power disappears in the uniform triplet.
def block(L,D,i,j,a,out):
    v=[0]*6
    v[i]=bracket(D,j,a)
    v[j]=-bracket(D,i,a)
    v[a]=bracket(D,i,j)
    r,h,k=out
    return bracket(L,r,h)*v[k]-bracket(L,r,k)*v[h]+bracket(L,h,k)*v[r]

# All equal triplet outputs: expand the three pairings using actual E tensor
# as independent Grassmann signs, not just relative soft algebra.
def exact_component(L,D,triples):
    state=amplitude(L,D,seed())
    mask=sum(variable(i,r) for r,triple in enumerate(triples) for i in triple)
    return state.get(mask,0)

def gravpoly(L,D,r,h,t,u,a=4,b=5):
    return bracket(L,r,b)**2*bracket(L,h,b)**2*bracket(D,t,a)**2*bracket(D,u,a)**2

fixtures=[
    ([(1,2),(2,-1),(3,1),(-1,4),(1,0),(0,1)],[(1,-3),(2,2),(-1,2),(3,-2)]),
    ([(-2,1),(1,3),(4,-2),(2,5),(1,0),(0,1)],[(2,1),(-3,2),(1,1),(4,-1)]),
    ([(3,2),(2,2),(1,-4),(-1,1),(1,0),(0,1)],[(3,2),(1,4),(-2,1),(1,-1)]),
]
count=0
for L,Db in fixtures:
    D=complete(L,Db)
    for r,h in itertools.combinations(range(4),2):
        t,u=[i for i in range(4) if i not in (r,h)]
        trip=(r,h,5)
        result=exact_component(L,D,[trip]*4)
        expected=48*gravpoly(L,D,r,h,t,u)
        assert result==expected,(L,D,r,h,result,expected)
        xs=block(L,D,0,1,4,trip)*block(L,D,2,3,4,trip)
        ys=block(L,D,0,2,4,trip)*block(L,D,1,3,4,trip)
        zs=block(L,D,0,3,4,trip)*block(L,D,1,2,4,trip)
        assert xs-ys+zs==0
        assert result==24*(xs*xs+ys*ys+zs*zs)
        count+=1
        if count==1: print("generic graviton fixture: raw=",result,"G=",expected//48,"normalized raw/24=",result//24)
assert count==18

L0,D0=fixtures[0]; D0=complete(L0,D0)
scalar=exact_component(L0,D0,[(0,1,4)]*4)
graviton=exact_component(L0,D0,[(0,1,5)]*4)
assert scalar==44236800 and graviton==5880000
assert Fraction(graviton,scalar)==Fraction(1225,9216)

# Direct symbolic decomposable-block invariant reduction for r=0,h=1.
v0,v1,d0,d1,d2,d3=s.symbols("v0 v1 d0 d1 d2 d3")
v=[v0,v1,0,0]; d=[d0,d1,d2,d3]
w=lambda i,j:v[i]*d[j]-v[j]*d[i]
X=w(0,1)*w(2,3);Y=w(0,2)*w(1,3);Z=w(0,3)*w(1,2)
assert s.expand(X-Y+Z)==0
assert s.expand(24*(X**2+Y**2+Z**2)-48*v0**2*v1**2*d2**2*d3**2)==0

# Independent soft differential normalizations with log at half order.
y=s.symbols("y",positive=True)
A,B=s.symbols("A B")
f=y**s.Rational(-1,2)*(A+B*s.log(y))
Delta=s.expand(y*y*(s.diff(f,y,2)-4*s.pi*s.diff(f,y)))
same=s.expand(-(y*y*s.diff(f,y,2)+2*y*s.diff(f,y)))
assert s.simplify(Delta-(y**s.Rational(1,2)*(2*s.pi*(A+B*s.log(y))-4*s.pi*B)+y**s.Rational(-1,2)*(s.Rational(3,4)*(A+B*s.log(y))-2*B)))==0
assert s.simplify(same-y**s.Rational(-1,2)*(A+B*s.log(y))/4)==0
print("18 exact full exterior graviton component tests; symbolic factor, soft/log response identities pass.")
