"""D385 direct scalar/BCC chart, exact angular BRST and ghost checks."""
import sympy as s
from itertools import combinations
import mpmath as m
m.mp.dps=45
z,v,y,R,u=s.symbols('z v y R u')
ii=s.I
def V(xs):return s.prod(xs[i]-xs[j] for i,j in combinations(range(len(xs)),2))
def B(xs):
    return s.factor(sum((-1)**i*V(xs[:i]+xs[i+1:])/(y-xs[i]) for i in range(4)))
B0=B([0,z,v,R])
F0=s.diff(ii*z*B([0,u,v,R])+ii*v*B([0,u,z,R]),u).subs(u,0)
FR=s.diff(-ii*z*B([0,v,R,u])-ii*v*B([0,z,R,u]),u).subs(u,R)
ratio0=s.factor(s.limit(s.factor(F0/B0),R,s.oo))
ratioR=s.factor(s.limit(s.factor(FR/B0),R,s.oo))
assert s.factor(ratio0 + ii*(v*y-2*v*z+y*z)/(y*(z-v)))==0
assert s.factor(ratioR + ii*(-v+2*y-z)/(z-v))==0
D=y*(y-z)*(y-v)
Ddef=s.factor(D*(ratio0-ratioR))
assert s.factor(Ddef-2*ii*(y-z)**2*(y-v)**2/(z-v))==0
for hold,move in ((v,z),(z,v)):
    f=1/(y-move)-1/y
    vert=s.factor(-s.Rational(1,4)*(2*D*s.diff(f,y)+s.diff(D,y)*f))
    assert s.factor(vert.subs(y,hold)+move/4)==0
    vert_def=s.factor(-s.Rational(1,4)*(2*Ddef*s.diff(f,y)+s.diff(Ddef,y)*f))
    assert s.factor(vert_def.subs(y,hold))==0
    assert s.factor(s.diff(Ddef,y).subs(y,hold))==0
# Generic offshell defect NOT identically zero, only at fixed closed PCO.
f=1/(y-z)-1/y
vdef=s.factor(-s.Rational(1,4)*(2*Ddef*s.diff(f,y)+s.diff(Ddef,y)*f))
assert vdef.subs({z:ii,v:-ii,y:2*ii})!=0

# Mamade raised direct ghost D: c∂²c with one position antighost
# leaves the second derivative of linear 3-c correlator; primitive c∂φ
# gives the same constant on z and v.
Vc=s.factor(s.limit(V([0,z,R])/R**2,R,s.oo))
assert s.diff(Vc,z,2)==0
assert s.diff(Vc,z)==s.diff(Vc,z).subs(z,v)
assert s.simplify(Vc/z-Vc.subs(z,v)/v)==0
# Equal offshell W weights; both Q_W terms beside odd chi primitive.
C0=s.limit(s.diff(V([0,u,R]),u).subs(u,0)/R**2,R,s.oo)
CR=s.limit(s.diff(V([0,R,u]),u).subs(u,R)/R**2,R,s.oo)
assert C0==CR==-1

# Fixed-χ-perpendicular on-shell physical-screen horizontal NSNS at h>0.
# D313 trace normalisation; DD classical derivative contraction.
alpha,h,l2=s.symbols('alpha h l2',positive=True)
extra=-alpha**2*l2/4
assert s.simplify(extra.subs(l2,4*h/alpha)+alpha*h)==0
# The second representation (PCO on W out of two closed): in common
# units matter DD product has one ψ at root and one at z -> 1/z;
# reflected right derivative i∂X into stretched exponent gives α'l/(2v).
# PCO gives α'l/2 at open root, same DD reflection; product is identical.
wprod=-alpha**2*l2/(4*z*v)
assert s.simplify(wprod.subs(v,1/z)-extra)==0

# Finite angular integral at Q=0 in common symmetric cutoff:
# antiderivative of (5−3 cos θ)/sin²θ has no constant at either endpoint.
th,delta=s.symbols('theta delta',positive=True)
base=-5*s.cot(th)+3/s.sin(th)
assert s.simplify(s.diff(base,th)-(5-3*s.cos(th))/s.sin(th)**2)==0
assert s.limit(base+2/th,th,0)==0
assert s.limit(base.subs(th,s.pi-delta)-8/delta,delta,0)==0
# Covariant metric trace in the zero-momentum chart has one extra DD and
# ND polarization. The h term is identical on the perpendicular slice;
# their difference is an exact boundary primitive with no DD constant.
difftrace=(1-s.cos(th))/s.sin(th)**2
assert s.simplify(s.trigsimp(s.diff(s.tan(th/2),th)-difftrace))==0
assert s.limit(s.tan(th/2),th,0)==0
assert s.limit(s.tan((s.pi-delta)/2)-2/delta,delta,0)==0

for Q in map(m.mpf, ['-3','-2','-1.5']):
    H=m.gamma((1-Q)/2)/(m.sqrt(m.pi)*m.gamma(1-Q/2))
    for hh in (m.mpf('.1'),m.mpf('.45')):
        def fp(th):
            E=m.sin(th/2)**(-Q)
            F=(5-3*m.cos(th))*(1+Q*(1+m.cos(th))/2)/m.sin(th)**2
            return (F-8*hh)*E-8/(m.pi-th)**2
        cut=m.mpf('1e-12')
        direct=m.quad(fp,[0,m.pi/2,m.pi-cut])-8/m.pi
        assert abs(direct-4*m.pi*(Q-2*hh)*H)<m.mpf('1e-9')
# For ξ averaged endpoint primitive proportional to cosθ (5−3cosθ)/sinθ,
# its DD Laurent expansion contains no constant.
vert_bar=s.cos(th)*(5-3*s.cos(th))/s.sin(th)
assert s.limit(vert_bar.subs(th,s.pi-delta)+8/delta,delta,0)==0
a,A,q=s.symbols('a A q',positive=True)
delt=2*s.atan(a*q/(2*A))
assert s.limit(8/delt-8*A/(a*q),q,0)==0
# Canonical fixed-Einstein source slope relative to pure instanton disk.
Y,g,M,dphys=s.symbols('Y g M Dphys',positive=True)
r=s.symbols('r',positive=True)
hphys=dphys**2*M**2/(4*s.pi**2*s.sqrt(Y))
D=lambda expression:Y*s.diff(expression,Y)
assert s.simplify(D(hphys)+hphys/2)==0
ratio=s.simplify(D(-hphys*r)/(-2*s.pi*Y))
assert s.simplify(ratio-(-hphys*r/(4*s.pi*Y)))==0

print('D385 direct angular, offshell defect, ghost primitive, collar and fixed-M source checks pass.')
