from fractions import Fraction as Q
import itertools
import sympy as s
# common χ-aligned weight and analytic contact enumeration
for k,d,p,r in itertools.product(range(0,5,2),range(0,5,2),range(5),range(0,5,2)):
    if r>k or d+r>4: continue
    A=2+p+Q(k+d-r,2)
    assert A>=2
    pref=p+2-Q(k,2)+Q(3*(k+d),4)+Q(k-d,4)-Q(r,2)
    assert pref==A
bad=[]
for a,p,l in itertools.product(range(5),range(5),range(0,9,2)):
    A=Q(a,2)+p+Q(3*l,4)
    if A<2: bad.append((a,p,l))
assert bad==[(0,0,0),(0,0,2),(0,1,0),(1,0,0),(1,1,0),(2,0,0),(3,0,0)]
# source rescaling counterexample and weighted slope
h,j,gamma=s.symbols('h j gamma'); K=-s.log(1-j**2)
assert s.simplify(gamma*h*j*s.diff(K,j)-2*gamma*h*j**2/(1-j**2))==0
assert sum(w*2*n*gamma for n,w in enumerate([5,-7,3]))==-2*gamma
# source-free fixed-stub first two Taylor coefficients
u,L,U=s.symbols('u L U',positive=True)
assert s.integrate(u**-3,(u,L,U))==1/(2*L**2)-1/(2*U**2)
assert s.integrate(-u**-4/4,(u,L,U))==-1/(12*L**3)+1/(12*U**3)
print('D346 independent review: common-axis weight, contact grades and countercontrol passed')
