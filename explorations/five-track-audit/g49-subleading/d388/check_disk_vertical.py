"""Exact mixed two-soft disk ghost fiber and BRST square diagnostics."""
import sympy as s
import mpmath as m
from itertools import product
u,v,q,qt,p,a,b,z=s.symbols('u v q qt p a b z')
qp,qtp=s.symbols('qp qtp')
r=(u,v,q,qt)
V=lambda x,y,w:(x-y)*(x-w)*(y-w)
C4=lambda x,rr:sum((-1)**j*V(*(rr[:j]+rr[j+1:]))/(x-rr[j]) for j in range(4))
V4=s.prod(r[i]-r[j] for i in range(4) for j in range(i+1,4))
assert s.cancel(C4(z,r)*s.prod(z-x for x in r)-V4)==0
# One free co-moving attachment identities, independent of normalizations.
Hbc=lambda aa:-qp*V(aa,v,qt)+qtp*V(aa,v,q)
assert Hbc(v)==0
assert s.expand(Hbc(q)-qp*V(v,q,qt))==0
assert s.expand(Hbc(qt)-qtp*V(v,q,qt))==0

# W local current, exact ordered eta eta' partial-xi partial-xi Wick.
eta=lambda x,w:1/(x-w)
D=-(s.diff(eta(p,a),a)*s.diff(eta(p,b),b,p)-s.diff(eta(p,b),b)*s.diff(eta(p,a),a,p))
D=s.factor(D)
assert s.cancel(D+2*(a-b)/((p-a)**3*(p-b)**3))==0
Dp=s.diff(D,p)
# General PCO crossing, with full differentiated ghost PCO.
# Polynomial quotient and simple/double pole at p verified independently.
def cross(H):
    Ha,Hb=H.subs(z,a),H.subs(z,b)
    Ddiff=(s.diff(Hb,b)+s.diff(Ha,a))/(b-a)-2*(Hb-Ha)/(b-a)**2
    return s.factor(s.diff(Ddiff,a,b))
for n in range(5):assert cross(z**n)==0
assert s.cancel(cross(1/(p-z))-D)==0
assert s.cancel(cross(1/(p-z)**2)+Dp)==0
c=s.symbols('c0:5'); F=sum(c[n]*z**n for n in range(5)); J=s.symbols('J')
H=F*(J-2/(p-z))
assert s.cancel(-cross(H)/4-F.subs(z,p)*D/2)==0
# t wedge: derive principal coefficients from actual C4 with W c(p) uncontracted.
# Use one generic q descent at a time, inspect both actual C4 rational normal-order limits.
A=s.prod((z-x)**2 for x in r)
subs={u:s.Rational(0),v:s.Rational(1),q:s.I+s.Rational(1,2),qt:-s.I+s.Rational(1,2),p:s.Rational(1,5)+s.I*s.Rational(6,5)}
for spectator in (q,qt):
    r4=(p,u,v,spectator)
    c3=V(u,v,spectator).subs(subs)
    C=C4(z,r4).subs(subs)
    pp=subs[p]; AA=A.subs(subs); Ap=AA.subs(z,pp); Apd=s.diff(AA,z).subs(z,pp)
    creg=s.cancel(C-c3/(z-pp)).subs(z,pp)
    jext=sum(1/(p-x) for x in r).subs(subs)
    assert s.simplify(Apd-2*jext*Ap)==0
    HH=s.cancel(AA*C*(jext-2/(pp-z)))
    h2=2*Ap*c3
    h1=-(Ap*jext*c3+2*Apd*c3+2*Ap*creg)
    HP=s.cancel(HH-h2/(pp-z)**2-h1/(pp-z))
    assert s.Poly(HP,z).degree()<=4
    # Direct QW normal ordered scalar terms equal crossing.
    CC=D.subs(p,pp); DD=Dp.subs(p,pp)
    direct=-Ap*jext*c3*CC/4-c3*(Apd*CC+Ap*DD)/2-Ap*creg*CC/2
    assert s.cancel((h1*CC-h2*DD)/4-direct)==0

# Finite actual p-fiber rectangle (stripped values; no crossing a=b or p).
m.mp.dps=42
pp=m.mpc('.2','1.2'); aa0=m.mpc('.21','.12');aa1=m.mpc('.24','.14');bb0=m.mpc('.71','.18');bb1=m.mpc('.73','.2')
rr=(m.mpf(0),m.mpf(1),m.mpc('.5','1'),m.mpc('.5','-1'))
v4=m.fprod(rr[i]-rr[j] for i in range(4) for j in range(i+1,4)); Jext=sum(1/(pp-x) for x in rr)
Fnum=lambda x:v4*m.fprod(x-r for r in rr)
Hnum=lambda x:Fnum(x)*(Jext-2/(pp-x))
P=lambda bb,aa:-(m.diff(Hnum,bb)/(bb-aa)-2*Hnum(bb)/(bb-aa)**2)/4
L=lambda aa,bb:P(bb,aa)-P(aa,bb)
corner=L(aa1,bb1)-L(aa1,bb0)-L(aa0,bb1)+L(aa0,bb0)
integ=m.quad(lambda x:m.quad(lambda y:-Fnum(pp)*((aa0+x*(aa1-aa0))-(bb0+y*(bb1-bb0)))/((pp-(aa0+x*(aa1-aa0)))**3*(pp-(bb0+y*(bb1-bb0)))**3)*(aa1-aa0)*(bb1-bb0),[0,1]),[0,1])
assert abs(integ-corner)<m.mpf('1e-36')
assert abs(corner)>m.mpf('1e-7')
print('finite mixed p ghost-square QW curvature =',m.nstr(corner,20),'direct-minus-corner error',m.nstr(abs(integ-corner),4))

# Connected two-W primitive, exact derivative in independent z,w variables.
w=s.symbols('w'); Vpoly=lambda x:V(x,u,v)
Potential=Vpoly(w)/(z-w)+s.diff(Vpoly(w),w,2)*w/2
assert s.cancel(s.diff(Potential,z)+Vpoly(w)/(z-w)**2)==0
assert s.cancel(s.diff(Potential,w)-Vpoly(z)/(z-w)**2)==0
assert s.cancel(Vpoly(z)*(1/(z-u)+1/(z-v))-s.diff(Vpoly(z),z))==0
# Relative open/closed current residues and outer arc in same linear frame.
JNS=1/(p-q)+1/(p-qt); JRR=1/(p-v)+1/(2*(p-q))+1/(2*(p-qt))
assert -2*s.residue(JNS,p,q)+s.limit(p*JNS,p,s.oo)==0
assert -s.residue(JRR,p,v)-2*s.residue(JRR,p,q)+s.limit(p*JRR,p,s.oo)==0
print('PASS: actual ghost endpoint, complete two-fiber QW crossings, finite fiber rectangle, connected two-W potential and relative collar checks')
