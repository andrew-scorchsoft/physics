"""Joint D349 projection from angular averages, protected steps and calibrated slopes."""
import sympy as s
from math import factorial as fac
x=s.symbols("x",positive=True)
def jet(n,m,q):
    k=2*(n-q)-m
    if k<0:
        return 0
    return x**(n-q)*fac(2*n+1)/s.Integer(fac(n+1)*fac(k)*(k+m+1))
keys=[(m,q) for q in range(3) for m in range(5-2*q)]
curv=(1,-2,1)
stat=(s.Rational(1,3),-s.Rational(4,3),1)
def combine(row,seq):
    return s.expand(sum(a*b for a,b in zip(row,seq)))
def ker(row,m,q):
    return combine(row,[jet(n,m,q) for n in range(3)])
assert len(keys)==9
for m,q in keys:
    print(m,q,ker(curv,m,q),ker(stat,m,q))
A,B,C,D,E,F=s.symbols("A B C D E F")
jets=[(0,0,A+B*x+F/x),(1,0,C+D/x),(0,1,E)]
def proj(row):
    poly=sum(x*f*ker(row,m,q) for m,q,f in jets)
    return s.expand(s.integrate(s.expand(poly)*s.exp(-x),(x,0,s.oo)))
assert s.simplify(proj(curv)-(F-2*D+2*E)/3)==0
assert s.simplify(proj(stat)-2*(B+2*C+4*E)/3)==0
# Adjoint derivatives retaining weight, compare to unintegrated kernels.
w=x*x*s.exp(-x)/6
for (m,q,_),ans in zip(jets,[x*w.diff(x,2),-4*x*w.diff(x),8*w-12*w.diff(x)]):
    assert s.simplify(ans-s.exp(-x)*x*ker(stat,m,q))==0
assert s.simplify(s.gamma(4)/s.gamma(s.Rational(7,2))-16/(5*s.sqrt(s.pi)))==0
# Rebuild each hard component by descending from its eight-bulk comparison.
c,b=s.symbols("c b")
u=s.symbols("u:3")
ds=[s.symbols("d%d_:%d"%(n,6+n)) for n in range(3)]
v=[u[n]-sum(ds[n]) for n in range(3)]
local=[A+(n+2)*B+2*n*C+(2*n*D+2*n*(2*n+1)*E+F)/(n+1) for n in range(3)]
hard=[y+8*b+u[n]-sum(c+d for d in ds[n]) for n,y in enumerate(local)]
for row,inc in [(curv,0),(stat,-2*c/3)]:
    val=combine(row,hard)
    assert s.simplify(val-proj(row)-combine(row,v)-inc)==0
    assert all(val.diff(d)==-row[n] for n in range(3) for d in ds[n])
    assert s.simplify(val-hard[2]-row[0]*hard[0]-row[1]*hard[1])==0
    assert val.diff(u[2])==1
print("All 21 ordered differences, both weighted projections and hard-only failure pass")
# A finite mixed strip with a common strength b_cut, in units b_cut/t.
strip=dict(zip([A,B,C,D,E,F],[-16,4,-4,5,1,8]))
assert all(s.simplify(expr.subs(strip))==0 for expr in local)
# Independent extraction of calibrated curvature from the separated 3 rows.
q,P1,P2,P3=s.symbols("q P1 P2 P3")
slopes=[q-2*(n*(2*n+1)*P1+4*n*P2+10*P3)/(2*n+5) for n in range(3)]
da,db=P2-3*P3,-P2+2*P3
assert s.expand(3*combine((5,-7,3),slopes)-3*(q+2*da)+2*(P1+da+2*db))==0
print("Finite mixed split and separated invariant pass")
