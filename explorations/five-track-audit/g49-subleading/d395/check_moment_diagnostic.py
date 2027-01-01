"""D395: independent labelled source moment and fixed-separation audit.
All gamma, angular and spinor tests exact; not a string worldsheet computation.
"""
from itertools import product
from math import factorial
import sympy as s

Q=s.Rational
# Normalised moment <r^p H^q> of the actual leading charge-one SWY measure,
# n = pairs, so radial measure after H integration is r^(2n+2)e^-r^2.
def moment(n,p,q):
    return s.simplify(s.gamma(q+3)/2*s.gamma(Q(2*n+3+p-q,2))/s.gamma(Q(2*n+3,2)))
for n in range(4):
    m=moment(n,1,0)
    assert s.simplify(moment(n,-1,0)/m)==Q(1,n+1)
    assert s.simplify(moment(n,0,1)/m)==Q(3,n+1)
    assert s.simplify(moment(n,3,0)/m)==n+2
assert moment(2,1,0)==16/(5*s.sqrt(s.pi))
# Exact S^2 angular average from Cartesian monomials (no trace-projection input).
u=s.symbols('u:3')
def avg(poly):
    result=0
    for powers,c in s.Poly(poly,*u).terms():
        if any(p%2 for p in powers): continue
        numerator=s.prod(s.factorial2(p-1) for p in powers)
        result+=c*numerator/s.factorial2(sum(powers)+1)
    return s.factor(result)
j=[s.Matrix(v) for v in [(1,2,3),(4,-1,2),(2,0,1),(1,3,4)]]
z=[s.Matrix(u).dot(x) for x in j]
part=[j[0].dot(j[1])*j[2].dot(j[3]),j[0].dot(j[2])*j[1].dot(j[3]),j[0].dot(j[3])*j[1].dot(j[2])]
assert avg(s.prod(z))==sum(part)/15
for i,k in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
    rest=[t for t in range(4) if t not in [i,k]]
    assert avg(s.prod(z[t] for t in rest))*j[i].dot(j[k])==j[i].dot(j[k])*j[rest[0]].dot(j[rest[1]])/3
# For each labelled pair the derivative of r j^2 is 2r J_i.J_j.
assert s.simplify(2*5*moment(2,-1,0)/moment(2,1,0))==Q(10,3)
assert s.simplify(2*3*moment(1,-1,0)/moment(1,1,0))==3

# Non-collinear on-shell spinor fixtures. The right Schouten products need not
# be equal. Their squares have ratios of Mandelstam invariants squared.
def br(M,i,j): return M[:,i].row_join(M[:,j]).det()
weights=[]
for cols in [(2,3,5,7),(3,-2,1,4),(2,1,4,-3)]:
    p,q,r,t=cols
    lam=s.Matrix([[1,0,p,q],[0,1,r,t]])
    til=s.Matrix([[-p,-r,1,0],[-q,-t,0,1]])
    assert lam*til.T==s.zeros(2)
    pairings=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    pp=[(br(til,i,j)*br(til,k,l))**2 for i,j,k,l in pairings]
    st=[br(lam,i,j)*br(til,i,j) for i,j,_,_ in pairings]
    assert all(st) and sum(st)==0
    assert s.simplify(pp[0]/sum(pp)-st[0]**2/sum(x*x for x in st))==0
    weights.append(pp[0]/sum(pp))
assert len(set(weights))==3 and any(w!=Q(1,3) for w in weights)
print('Physical labelled partition weights:',weights)

# Singlet two-leg irreps at minimum derivative order, after saturating the
# exact modes on those two legs. L/R count spinors for each leg; equal counts
# within a contracted species because only two independent spinors are present.
# hel = L_i-R_i; top +2, bottom -2. With one top the four left indices are free.
def pair_singlets(L,R,hel,contract_left):
    return [(la,L-la,ra,R-ra) for la,ra in product(range(L+1),range(R+1))
            if la-ra==hel[0] and (L-la)-(R-ra)==hel[1]
            and 2*ra==R and (not contract_left or 2*la==L)]
assert pair_singlets(0,4,(-2,-2),True)==[(0,0,2,2)]
assert pair_singlets(4,4,(2,-2),False)==[(4,0,2,2)]
assert pair_singlets(8,4,(2,2),True)==[(4,4,2,2)]

# Labelled moment rows + two readings of D^2 R F^2. All coefficients normalized
# in units of m_n, where n counts pairs. dprime includes H and inverse-r terms.
y0,y1,y2,c,cT,d,a,b,e1,e2,w=s.symbols('y0 y1 y2 c cT d a b e1 e2 w')
dp=b+3*a
B=w*e2+2*(1-w)*e1
r0=y0+c+cT
r1top=y1+c+2*d+dp+3*e2
r1bottom=y1+cT
r2=y2+2*d+2*dp/3+Q(10,3)*B
cTfix=s.solve(r1top-r1bottom,cT)[0]
L=3*(y2-2*y1+y0)
I=-dp+10*B-9*e2
assert s.expand((3*r2-L-6*r1bottom+3*r0-I).subs(cT,cTfix))==0
assert s.expand(I.subs(w,Q(1,3)))==-dp+Q(40,3)*e1-Q(17,3)*e2
assert s.expand(I.subs(e1,e2/2))==-dp+e2

# Fixed separation h: normalised r distribution Gamma(2n+6, h).
# For a H term its relative slope is a, for b/r it is b/(2n+5).
D1=2*a+(2*b+6*e2)/7
D2=2*a+(2*b+10*B)/9
assert s.expand(9*D2-Q(21,2)*D1-I)==0
M=s.Matrix([D1,D2.subs(e1,e2/2)]).jacobian([a,b,e2])
assert M.rank()==2 and M*s.Matrix([-1,4,1])==s.zeros(2,1)
assert s.Matrix([[-3,-1,1]])*s.Matrix([-1,4,1])==s.zeros(1,1)
assert s.Matrix([[-3,-1,1],list(M[0,:])]).rank()==2
# Counterexample passes both lower protected rows + c + L + p2 + matching S1.
# All scalar and bottom-only coefficients zero; e1=e2/2 enforces full Bose shape.
fixture={y0:0,y1:0,y2:0,c:0,cT:0,d:0,a:0,b:-3,e1:Q(1,2),e2:1}
assert [s.simplify(x.subs(fixture)) for x in (r0,r1top,r1bottom,L,D1,D2,I,r2)]==[0,0,0,0,0,Q(4,9),4,Q(4,3)]
# Reviewer field-coordinate ambiguity. It changes the individual slopes but not I.
shift={a:0,b:1,e1:Q(1,2),e2:1,d:-2}
assert I.subs(shift)==0
assert D1.subs(shift)==Q(8,7) and D2.subs(shift)==Q(4,3)
assert s.simplify((r2-y2).subs(shift))==0
print('Angular weights, separate H/inverse-r marks, invariant rank two, and one-slope failure all pass.')
