"""D469 independent exact chart-difference potential, not absolute A0."""
from itertools import product
import sympy as s
p,q,x,z=s.symbols("p q x z")
V=-( -p**3*q**2 + p**3*q*x**2 + p**3*q*x - p**3*x**2 - p**2*q**3 - 2*p**2*q**2*x**2 + 4*p**2*q**2*x + 2*p**2*q**2 - 2*p**2*q*x**2 - 3*p**2*q*x + 2*p**2*x**2 + p*q**3*x**2 + p*q**3*x - 2*p*q**2*x**2 - 3*p*q**2*x + 2*p*q*x**3 + 2*p*q*x**2 - p*x**3 - q**3*x**2 + 2*q**2*x**2 - q*x**3)/(4*p*q*x*(p-q)**2*(x-1))
W=(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
middle=[]
for k in range(4):
    y=1-x if k%2 else x
    P,R=s.Integer(-1),s.Integer(2)
    for _ in range(k):P,R=1-y/P,1-y/R;y=1-y
    middle.append((P,R))
Vmid=s.factor(sum(s.factor(V.subs({p:P,q:R},simultaneous=True)) for P,R in middle)/4)
Wmid=s.factor(sum(s.factor(W.subs({p:P,q:R},simultaneous=True)) for P,R in middle)/4)
J=s.factor(-(Vmid+s.Rational(1,8))/x-Wmid)
F=x/36+(16*x-5)/(72*x*x-72*x)-7*s.log(x)/36+7*s.log(2-x)/216+5*s.log(1-x)/18-s.log(x+1)/216
assert s.factor(s.diff(F,x)-J)==0
o=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
xx=4*z/(1+z)**2
P=[1-(1-z)/(1+z)/u for u in o]
R=[4*z/((1+z)*(1+z-(1-z)*u)) for u in o]
JL=[]
for right in [False,True]:
    triples=[(1-xx/pp,1-xx/rr,1-xx) if right else (pp,rr,xx) for pp,rr in product(P,R)]
    va=s.factor(sum(s.factor(V.subs({p:pp,q:rr,x:xxr},simultaneous=True)) for pp,rr,xxr in triples)/9)
    wa=s.factor(sum(s.factor(W.subs({p:pp,q:rr,x:xxr},simultaneous=True)) for pp,rr,xxr in triples)/9)
    assert s.limit(va,z,0)==-s.Rational(1,8)
    assert s.limit(wa,z,0)==(s.Rational(7,32) if right else -s.Rational(135,32))
    Dlog=-2*z/(1-z*z) if right else -1-2*z*z/(1-z*z)
    ji=s.factor((va+s.Rational(1,8))*Dlog/z-wa*xx*(1-z)/(z*(1+z)))
    assert s.limit(ji,z,0).is_finite
    JL.append(ji)
Jt=s.factor(sum(JL))
want=-(708588*z**10-413343*z**9+88938*z**8-199746*z**7+545418*z**6-141408*z**5+35310*z**4+11010*z**3-4030*z**2+63*z-16)/(4*(z-1)**3*(z+1)*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
assert s.factor(Jt-want)==0
G=-3*z-(-213647*z**3+143037*z**2+11087*z-2077)/(81000*z**4-162000*z**3+80000*z**2+2000*z-1000)-s.Rational(231943,40000)*s.log(1-z)+s.Rational(19,24)*s.log(s.Rational(1,3)-z)+s.Rational(207,1600)*s.log(s.Rational(1,9)-z)-s.Rational(2483,10000)*s.log(z+s.Rational(1,9))-s.Rational(5,12)*s.log(z+s.Rational(1,3))+s.Rational(517,400)*s.log(z+1)
assert s.factor(s.diff(G,z)-Jt)==0
# All denominator poles outside integration 0 <= z <= 1/36 for alpha>=3.
assert s.factor(81000*z**4-162000*z**3+80000*z**2+2000*z-1000)==1000*(z-1)**2*(9*z-1)*(9*z+1)
def potential(a):
    a=s.Integer(a)
    z0=1/(4*a*a);x0=4*z0/(1+z0)**2
    return (F.subs(x,1-x0)-F.subs(x,x0)+G.subs(z,z0)-G.subs(z,0))/4
P=[potential(a) for a in [3,5,8]]
for a,v in zip([3,5,8],P):print(a,v.evalf(40),flush=True)
print("5−3", (P[1]-P[0]).evalf(40))
print("8−3", (P[2]-P[0]).evalf(40))
print("exact central and universal tail antiderivatives PASS; chart-difference potential only")
