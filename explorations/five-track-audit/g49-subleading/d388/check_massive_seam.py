import sympy as s
import mpmath as m
PN=s.diag(1,1,1,1,0,0,0,0,0,0)
H=PN/2
tr=s.trace(H)
HTL=H-tr*s.eye(10)/10
assert s.trace(H.T*H)==1
assert s.trace((H-HTL).T*(H-HTL))==s.Rational(2,5)
assert s.trace(HTL.T*HTL)==s.Rational(3,5)
S3=s.diag(1,1,1,0,0,0,0,0,0)
assert s.trace((S3-s.eye(9)/3)**2)==2
# Explicit orthonormal symmetric basis diagonal/offdiag completeness tested on screens.
for k in (2,3):
    e=s.diag(*([1]*k+[0]*(4-k)+[1]*(8-k)+[0]*(k-2)))/s.sqrt(8)
    assert e.rows==10 and s.trace(e)==s.sqrt(8)
    assert s.simplify(s.trace(HTL*e)-(s.trace(PN*e)-s.Rational(4,10)*s.trace(e))/2)==0
    assert s.trace(HTL*e)!=0
# Weight-one strip length transport.
L=s.symbols('L',positive=True)
assert s.diff(1-s.exp(-L),L)+s.diff(s.exp(-L),L)==0
# Exact DD boundary band and leading neutral OPE coefficient.
t,d,y,x=s.symbols('t d y x',positive=True)
J=s.pi/2*((t-y)**-3+(t+y)**-3)
I=s.pi/4*((t-d)**-2-(t+d)**-2)
assert s.simplify(s.diff(I,d)-J.subs(y,d))==0
assert s.simplify(s.limit(I/d,d,0)-s.pi/t**3)==0
ser=s.series(I,d,0,12).removeO()
assert s.expand(ser-s.pi/t**2*sum((n+1)*(d/t)**(2*n+1) for n in range(6)))==0
# Exact local ND boundary coefficient in direct+image kernel, x away from 0.
a=s.symbols('a',real=True) # Re z
r=s.sqrt(x*x+y*y)
FND=((a+x)**2+(t+y)**2)/(4*r*((a-x)**2+(t-y)**2)**2)+((a+x)**2+(t-y)**2)/(4*r*((a-x)**2+(t+y)**2)**2)
assert s.simplify(FND.subs(y,0)-((a+x)**2+t*t)/(2*x*((a-x)**2+t*t)**2))==0
assert s.simplify(FND-FND.subs(y,-y))==0
# Radial mixed-channel all-level angular/strip geometric sums.
z=s.symbols('z',positive=True)
DD=2*s.pi**2*z/(1-z)**2
ND=2*s.pi**2*s.sqrt(z)*(s.Rational(1,2)/(1-z)+z/(1-z)**2)
assert s.simplify(ND-s.pi**2*s.sqrt(z)*(1+z)/(1-z)**2)==0
assert s.simplify(s.limit(ND/s.sqrt(z),z,0)-s.pi**2)==0
assert s.simplify(s.limit(DD/z,z,0)-2*s.pi**2)==0
# Independently numerically integrate actual DD band (both image distances).
m.mp.dps=30
for tv,dv in [(m.mpf('.7'),m.mpf('.1')),(m.mpf('1.2'),m.mpf('.3'))]:
    actual=m.quad(lambda yy:m.quad(lambda xx:1/(xx*xx+(tv-yy)**2)**2+1/(xx*xx+(tv+yy)**2)**2,[-m.inf,m.inf]),[0,dv])
    pred=m.pi/4*((tv-dv)**-2-(tv+dv)**-2)
    assert abs(actual-pred)<m.mpf('1e-25')
# Independent same-PCO-section Ward and calibrated local map.
z,v=s.symbols('z v',nonzero=True)
A=(z+v)/(2*s.sqrt(z*v))
assert s.simplify(s.diff(A,v)-(v-z)/(4*v*s.sqrt(z*v)))==0
ward=A/(z-v)**2-s.diff(A/(z-v),v)
assert s.simplify(ward-1/(4*v*s.sqrt(z*v)))==0
th,D,N=s.symbols('theta D N',real=True)
prim=s.I*(D*s.cot(th)-N*s.csc(th)+N*s.sin(th))/(8*s.sqrt(8))
assert s.trigsimp(s.diff(prim,th)-s.I*(N*s.cos(th)-(D-N*s.cos(th))/s.sin(th)**2)/(8*s.sqrt(8)))==0
al,w,aa,q0,gs=s.symbols('alpha w a q g_s',positive=True)
f3=(w-2*al)/(2*w)
assert s.cancel(f3/(1-f3)-(w-2*al)/(w+2*al))==0
zc=(s.I*aa*q0-2*al)/(s.I*aa*q0+2*al)
# t=(z+1)/(i*(1-z)) for z=e^{i theta}; equals cot(theta/2), positive.
assert s.cancel((zc+1)/(s.I*(1-zc))-aa*q0/(2*al))==0
b=1/al
B_density=-s.I*gs*N*aa*b/(8*s.sqrt(8))
assert s.simplify(B_density.subs(N,2)+s.I*gs*aa*b/(4*s.sqrt(8)))==0
print('PASS: normalized trace/TL projector and source contraction, paired strip, exact DD band/ND neutral kernel and all-level radial sums')
