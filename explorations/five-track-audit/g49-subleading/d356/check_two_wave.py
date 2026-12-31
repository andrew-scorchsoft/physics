"""Fixed N=2 test in the regular photon class of TWO-WAVE.md."""
from itertools import combinations, product
import sympy as s

weights = [1]*4 + [-1]*4
for a in range(9):
    vals = [sum(q) for q in combinations(weights,a)]
    assert max(vals)==min(a,8-a)
    assert vals.count(4) == (a==4)
assert max(sum(q) for q in combinations([2,0,-2]+[0]*5,4))==2
u,v,w,z = s.symbols("u v w z")
frame = s.kronecker_product(s.Matrix([[u,v],[w,z]]),s.eye(4))
assert s.expand(frame.det()-(u*z-v*w)**4)==0

def trial(cols):
    def sq(i,j):
        return s.det(s.Matrix([cols[i],cols[j]]))
    S = [sq(0,i)**2*sq(j,k)**2 for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]]
    angles = [(u,v),(w,z),(1,0),(0,1)]
    def ang(i,j):
        return s.det(s.Matrix([angles[i],angles[j]]))
    odd = 0
    for i,j in product((0,1),(2,3)):
        k,l=1-i,5-j
        odd += ang(i,l)/ang(j,l)*(sq(i,k)**2*sq(i,l)*sq(j,l)+sq(i,l)**2*sq(i,k)*sq(j,k))
    return S,odd

tests = [trial([(1,0),(0,1),(1,1),(1,a)]) for a in (2,3,4)]
assert s.Matrix([r for r,_ in tests]).rank()==3
print("independent angles:",tests[0])
assert tests[0] == ([1,1,4],6*u+3*z)
assert s.diff(tests[0][1],u)!=0
C,D,d,g,b,a=s.symbols("C D d bG cB alpha")
H1=2*C+D+3*d
H2=2*C+(2*D+10*d)/3
sol=s.solve([H1-2*(g-b),H2-2*(g-b)],(C,D))
assert sol=={C:g-b-2*d,D:d}
for H in (H1,H2):
    assert s.expand(H.subs({C:C-4*a,D:D+2*a,d:d+2*a})-H)==0
for n in range(3):
    m=s.gamma(n+2)/s.gamma(n+s.Rational(3,2))
    assert s.simplify(s.gamma(n+1)/s.gamma(n+s.Rational(3,2))/m-1/(s.Integer(n)+1))==0
assert s.expand(sum(f*(2*g-n*b) for n,f in enumerate([1,-2,1])))==0
print("two helicity constraints",sol,"and matched curvature pass")
