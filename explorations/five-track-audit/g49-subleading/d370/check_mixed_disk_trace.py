"""D370 one decorated mixed-NS, two-rigid-ghost disk.
Checks ghost/picture count, free spin exponents, Pauli trace magnitude,
and horizontal moduli-form selection/coordinate-dependence, not full BV sewing.
"""
from itertools import product
from fractions import Fraction as F
import sympy as s
# 2 closed RNS/NSR ghost states, chi*, W*, W
Nbulk,Nopen=2,3
dim=2*Nbulk+Nopen-3
G=1+1+2+2+1
pic=2*(F(-1,2)-1)-3
assert dim==4 and G-dim==3 and -2-pic==4
# After X0Y at each ghost, remaining chiral picture and two open raises.
assert pic+4==-2
# Each open c* (ghost number 2) is c1 c0. b0 contracts with c0, passing c1.
# b0(c1 c0)|0> = -c1|0>; two such radius tangents provide both missing b.
assert (-1)**2==1
print("ghost number 7, four b tangents, four PCOs; two antifield b0 descents")

# Chiral free-boson charge assignments: spin charges 5 planes plus phi exponent.
# Two currents same positive 10D chirality, opposite dotted spins.
A=(F(1,2),F(-1,2),F(1,2),F(1,2),F(-1,2),F(-1,2))
B=(F(-1,2),F(1,2),F(1,2),F(-1,2),F(1,2),F(-1,2))
chi=(0,0,-1,0,0,-1)
# W/W* after raising with tangent supercurrents: opposite undotted spin weights, picture 0.
U=(F(1,2),F(1,2),0,0,0,0)
V=(F(-1,2),F(-1,2),0,0,0,0)
def exp(a,b):
    return sum(x*y for x,y in zip(a[:5],b[:5]))-a[5]*b[5]
assert all(sum(v[i] for v in (A,B,chi,U,V))==0 for i in range(5))
assert sum(v[-1] for v in (A,B,chi,U,V))==-2
assert exp(A,B)==-1 and exp(A,chi)==exp(B,chi)==-1
assert exp(U,V)==F(-1,2)
assert all(exp(u,v)==0 for u in (A,B,chi) for v in (U,V))
# Two matter excitations at conjugate twists have power -3/2, so net W*W power -2.
assert exp(U,V)-F(3,2)==-2
# Same 10D chirality and normal sum is a nonzero unit vector (third plane).
assert s.prod(2*v for v in A[:5])==s.prod(2*v for v in B[:5])==1
assert tuple(A[i]+B[i] for i in range(2,5))==(1,0,0)
print("matter exponents: (z1-z2)^-1 (z1-u)^-1 (z2-u)^-1, W*W pair^-2")

# Dotted inverse antisymmetric pairing and ordinary 4D Pauli contraction.
# Show magnitude without asserting an overall BPZ/cocycle convention.
eps=s.Matrix([[0,1],[-1,0]])
inv=eps.inv()
trace=sum(inv[i,j]*2*eps[i,j]*inv[a,b]*eps[a,b] for i,j,a,b in product(range(2),repeat=4))
assert abs(trace)==8
# RNS matter raise norm (2 sqrt(alpha'))^-1 twice, two-point tau norm alpha'/4
# and two X0Y norm 1/4 each, all stripped from remaining spin normalizations.
alpha=s.symbols("alpha",positive=True)
assert s.simplify((1/(2*s.sqrt(alpha)))**2*(alpha/4)/16)==s.Rational(1,256)
print("nonzero inverse-pair Pauli/raised-spin contraction magnitude 8; stripped PCO/tau factors 1/256")

# Exterior form of horizontal decorated section:
# bulk coordinates (x1,y1,x2,y2); fixed open maps give at most dz1,dz2.
x1,y1,x2,y2,t=s.symbols("x1 y1 x2 y2 eta",real=True)
dz1=s.Matrix([[1,s.I,0,0]])
dz2=s.Matrix([[0,0,1,s.I]])
# symmetric tiny real log radius deformations at chi* and W*: y1+y2 and y1*y2.
drchi=s.Matrix([[0,t,0,t]])
drw=s.Matrix([[0,t*y2,0,t*y1]])
wedge=s.simplify(s.Matrix.vstack(dz1,dz2,drchi,drw).det())
assert s.simplify(wedge**2-t**4*(y1-y2)**2)==0 and wedge!=0
# Two fixed maps => rank2 horizontal; any third/fourth tangent killed.
assert s.Matrix.vstack(dz1,dz2,s.zeros(1,4),s.zeros(1,4)).det()==0
z1=x1+s.I*y1;z2=x2+s.I*y2;u=-1
kernel=1/((z1-z2)*(z1-u)*(z2-u))
at={x1:0,y1:1,x2:s.Rational(1,2),y2:2,t:s.Rational(1,100)}
coeff=s.simplify((wedge*kernel).subs(at))
assert coeff!=0
print("fixed-map horizontal 4-form = 0; radius-dependent coefficient at example point =",coeff)
