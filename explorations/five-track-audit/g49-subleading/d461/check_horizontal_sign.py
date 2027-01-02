"""Independent generic-coordinate CFT audit of the raw-to-oriented Schiffer sign."""
from itertools import combinations
import sympy as s
x,z,u,v,r,p,a,d,b=s.symbols("x z u v r p a d b")
def phi(rows):
    return s.prod((y-w)**(-n*m) for (y,n),(w,m) in combinations(rows,2))
def vand(cs):
    return s.prod(y-w for y,w in combinations(cs,2))
# X+2 split: eta(a)e^(2phi)(d)b(b), operator -(2da+dd+db)/4.
# Raw external residue/odd regrouping leaves the sign and 1/16 below.
cs=[x,z,u,r]
bc=vand(cs)/s.prod(y-b for y in cs)
F=-phi([(x,-1),(z,-1),(r,-2),(d,2)])*bc/(r-a)**2
A=s.factor((2*s.diff(F,a)+s.diff(F,d)+s.diff(F,b)).subs({a:p,d:p,b:p})/(16*(x-z)*(u-v)**2))
# W ghost branch and detached matter X+1, with G at the last position.
F=-phi([(x,-1),(z,-1),(u,1),(r,-2),(p,1)])*vand([x,z,r])/(r-u)**2
B=s.factor(F/(16*(x-z)*(p-u)*(p-v)**2))
# Both raw b residues are retained in H; the last matter G crosses odd V.
H=A-B
ref=-(x-u)*(z-u)/(16*(x-z)*(u-v)**2)
Vr=-(p-r)**2*(x-u)*(x-v)*(z-u)*(z-v)/(16*(p-u)*(p-v)*(u-v)*(r-x)**2*(r-z)**2)
Vrho=-(r-x)*(r-z)/(x-z)*Vr
assert s.factor(H-ref-s.diff(Vrho,v))==0
assert s.factor(H-ref+s.diff(Vrho,v))!=0
fixture={x:0,z:1,u:2,v:3,r:s.Rational(3,2),p:s.Rational(7,4)}
assert [f.subs(fixture) for f in (A,B,H,ref,s.diff(Vrho,v),Vr,Vrho)]==[
    -s.Rational(5,24),-s.Rational(7,50),-s.Rational(41,600),
    s.Rational(1,8),-s.Rational(29,150),s.Rational(4,15),s.Rational(1,5)]
for q in [s.Rational(8,5),s.Rational(5,2),s.Rational(4)]:
    g={**fixture,p:q}
    assert (H-ref-s.diff(Vrho,v)).subs(g)==0
print("D461 generic horizontal H=ref+dv Vraw, wrong sign rejected, 4 exact fixtures pass.")
