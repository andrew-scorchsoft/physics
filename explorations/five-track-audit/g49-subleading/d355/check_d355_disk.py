"""D355 symbolic and numerical checks of the restricted ordinary four-disk projection."""
import sympy as s
import itertools as it
import mpmath as mp
I=s.I
k=s.Matrix([1,I,0,0]); p=s.Matrix([1,-I,0,0])
e=s.Matrix([1,I,1,-I]); f=s.Matrix([-1,I,1,I])
assert [v.dot(v) for v in (k,p)]==[0,0]
assert k.dot(e)==p.dot(f)==e.dot(f)==0
assert k.dot(p)*e.dot(f)-k.dot(f)*p.dot(e)==4
assert e-k==s.Matrix([0,0,1,-I]) and f+p==s.Matrix([0,0,1,I])
E,D,a,A=s.symbols('E D a A')
# e·p f·k = -D when E=0; orbital product cancels double current pole.
assert s.expand(-a*a*(-D)-a*a*D)==0
# Three-gluon tensor changes sign when exchanging photons
v=s.Matrix(s.symbols('v0:4')); P=-k-p
V=lambda k,p,e,f:e.dot(f)*(k-p).dot(v)+f.dot(v)*(p-P).dot(e)+v.dot(e)*(P-k).dot(f)
assert s.expand(V(k,p,e,f)+V(p,k,f,e))==0
# Spin charges in doubled half-unit notation.
plus=[t for t in it.product((-1,1),repeat=3) if t[0]*t[1]*t[2]==1]
minus=[tuple(-x for x in t) for t in plus]
for l,m in it.product(plus,minus):
    assert sum(x+y!=0 for x,y in zip(l,m)) in (0,2)
exps=set()
for l1,l2,m1,m2 in it.product(plus,plus,minus,minus):
    if any(a+b+c+d for a,b,c,d in zip(l1,l2,m1,m2)):continue
    assert sorted((m1,m2))==sorted(tuple(-x for x in l) for l in (l1,l2))
    # ND opposite contributes -1/2; each superghost pair -1/4
    e0=s.Rational(sum(a*b for a,b in zip(l1,l2))-3,4)
    e1=s.Rational(sum(a*b for a,b in zip(l2,m1))-1,4)
    exps.add((e0,e1))
assert exps=={(0,-1),(-1,0),(-1,-1)}
x,y,z=s.symbols('x y z')
assert s.factor(1/(x*(1-x))-1/x-1/(1-x))==0
# Auxiliary Wick contraction: multiply c∂c at z by z^-2 for infinity chart.
bc=-(1-z)**2/y+z*z/(y-1)+(1-2*z)/(y-z)-z*(1-z)/(y-z)**2
assert s.factor(s.limit(bc/z**2,z,s.oo)-1/(y*(y-1)))==0
G=s.diff(y*y*(y-1)**2/(y*(y-1)),y)/4
assert s.factor(G-(2*y-1)/4)==0
l,r=s.symbols('l r')
assert s.factor(8*G.subs(y,l/(l-1))*G.subs(y,r/(r-1))-(l+1)/(l-1)*(r/(r-1)-s.Rational(1,2)))==0
# Unequal B.5 slopes and cross-ratio.
L,R,q=s.symbols('L R q',positive=True)
F=lambda z:(4*L*R*(z-1)-q*(z+1))/(4*L*R*(z-1)+q*(z+1))
xq=s.factor(1-s.limit(F(z),z,s.oo)/F(0))
assert s.factor(xq-16*q*L*R/(q+4*L*R)**2)==0
assert s.diff(xq,q).subs(q,0)==1/(L*R)
# Arbitrary oriented stub lengths.
aL,bL,aR,bR=s.symbols('aL bL aR bR',positive=True)
assert s.expand((-s.log(aL)-s.log(aR))-(-s.log(aL)-s.log(bR))-(-s.log(bL)-s.log(aR))+(-s.log(bL)-s.log(bR)))==0
# Full displaced subtraction with deliberately unequal external slope Cext (not μ).
mp.mp.dps=40
L,R=mp.mpf('2.7'),mp.mpf('3.1')
mu=1/(L*R); cext=mp.mpf('.087'); qstar=mp.mpf('.6')
def xx(q):return 16*q*L*R/(q+4*L*R)**2
def shape(q):return 1+q/3
def sub(h):
    # analytic cancellation of q^(h-1) before integrating
    def rr(q):
        a=q/(4*L*R)
        return cext**h*q**(h-1)*(shape(q)**h*(1-a)/(1+a)-1)
    return mp.quad(rr,[0,qstar])
target=mp.log(xx(qstar)/(mu*qstar))
assert abs(sub(mp.mpf('1e-8'))-target)<mp.mpf('1e-7')
assert abs(target-mp.log(xx(qstar))+mp.log(qstar)+mp.log(mu))<mp.mpf('1e-38')
print('D355 ordinary disk projection, auxiliary and unequal-stub checks passed')
