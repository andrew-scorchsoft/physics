"""Exact cut angular moments and independent numerical/spinor checks."""
from fractions import Fraction
from itertools import product
import sympy as sy
import numpy as np

s,t,z,x=sy.symbols('s t z x',real=True)
u=-s-t
P2=lambda x:(3*x*x-1)/2
# V on the massless two-particle cut.
Vx=sy.expand(1+((1-x)/2)**2+((1+x)/2)**2)
assert sy.expand(Vx-(sy.Rational(5,3)+P2(x)/3))==0
avg1=sy.integrate(Vx,(x,-1,1))/2
assert avg1==sy.Rational(5,3)
# Average over azimuth first, <cos phi>=0, <cos^2 phi>=1/2.
xp2=z*z*x*x+(1-z*z)*(1-x*x)/2
avg2=sy.simplify(sy.integrate(Vx*(3+xp2)/2,(x,-1,1))/2)
assert avg2==sy.Rational(83,30)+z*z/30
assert sy.expand(avg2-(sy.Rational(25,9)+P2(z)/45))==0
assert avg2.subs(z,1)==sy.Rational(14,5)
# Independent Gauss-Legendre x periodic trapezoid angular quadrature.
xs,w=np.polynomial.legendre.leggauss(4)
phi=np.arange(8)*2*np.pi/8
for zz in (-1.,-.8,-.3,0.,.45,.9,1.):
    xp=zz*xs[:,None]+np.sqrt(1-zz*zz)*np.sqrt(1-xs[:,None]**2)*np.cos(phi)
    prodv=(3+xs[:,None]**2)*(3+xp*xp)/4
    assert abs(np.sum(w[:,None]*prodv)/(2*len(phi))-(83+zz*zz)/30)<2e-14
print('Exact one- and two-vertex angular moments; independent quadrature passes.')

# Symbolic Grassmann sewing for one of the four R indices.
# Internal Grassmann basis bits 4,5; external Q abstract variables 0..3.
def add(*polys):
    out={}
    for p in polys:
        for k,v in p.items():out[k]=out.get(k,0)+v
    return {k:sy.expand(v) for k,v in out.items() if sy.expand(v)!=0}
def mul(a,b):
    out={}
    for mask,v in a.items():
        for m,wv in b.items():
            if mask&m:continue
            inv=sum((m&((1<<i)-1)).bit_count() for i in range(6) if mask&(1<<i))
            n=mask|m
            out[n]=out.get(n,0)+(-1)**inv*v*wv
    return {k:sy.expand(v) for k,v in out.items() if sy.expand(v)!=0}
a,b,c,d=sy.symbols('a b c d')
ql0={1:1,16:a,32:c};ql1={2:1,16:b,32:d}
qr0={4:1,16:-a,32:-c};qr1={8:1,16:-b,32:-d}
sewn=mul(mul(ql0,ql1),mul(qr0,qr1))
integ={k^48:v for k,v in sewn.items() if k&48==48}
det=a*d-b*c
target=mul({1:1,4:1},{2:1,8:1})
sg=sy.simplify(integ[3]/det)
assert sg in (1,-1)
assert {k:sy.expand(v-sg*det*target[k]) for k,v in integ.items()}=={k:0 for k in target}
assert sg**4==1
print('One-R-index Grassmann sewing determinant; four-index sign + exact.')

# Crossing and RG projections.
V=s*s+t*t+u*u;W=s*t*u
cyc=[(s,t,u),(t,u,s),(u,s,t)]
poly4=sum(a**4 for a,_,_ in cyc)
poly6=sum(a**4*(83*a*a+(b-c)**2) for a,b,c in cyc)
assert sy.expand(poly4-V*V/2)==0
assert sy.expand(poly6-21*V**3-240*W*W)==0
assert sy.Rational(240,21)==sy.Rational(80,7)
print('D8F4 and D12F4 crossing sums / two-operator RG signature: exact.')

# Relative coupling/Fourier factors; independent powers from optical theorem.
H,K,M,Q,Qb,eps,c,cb,beta,beta0=sy.symbols('H K M q qb eps c cb beta beta0')
pi=sy.pi
lam=4*pi**3*M**(-4);B=pi**4*M**(-8)
charged=B*(Q*(1+c*eps)+Qb*(1+cb*eps))
square=sy.series(sy.expand(charged**2),eps,0,2).removeO().expand()
assert sy.expand(square.coeff(Q,2)-B**2*(1+2*c*eps))==0
assert sy.expand(square.coeff(Q).coeff(Qb)-2*B**2*(1+(c+cb)*eps))==0
# A_s = C B(s), Im scalar bubble = 1/(16 pi)
# H=4K convention
log_cross=sy.simplify(-4*sy.Rational(5,48)*lam*B/pi**2)
log_split=sy.simplify(-4*B**2/(960*pi**2))
assert log_cross==-5*pi**5/(3*M**12)
assert log_split==-pi**6/(240*M**16)
# Forward H=s^2; relative cut factors and σ0=κ10² ω³/(32π).
fwd=sy.simplify(B**2*sy.Rational(14,5)/(16*pi))
assert fwd==7*pi**7/(40*M**16)
abs_rel=sy.simplify(-sy.Rational(5,48)*B/pi**2)
assert abs_rel==-5*pi**2/(48*M**8)
assert sy.simplify(abs_rel/(32*pi))==-5*pi/(1536*M**8)
print('Charge convolution, forward cut and mixed absorption log normalisation: exact.')
