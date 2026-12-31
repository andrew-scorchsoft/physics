"""D379. External transport, anomaly normalisation and numerical obstruction examples."""
import sympy as s
I,pi=s.I,s.pi
x,y=s.symbols('x y',real=True,positive=True)
def U(f): return y*(s.diff(f,x)+I*s.diff(f,y))
def V(f): return y*(s.diff(f,x)-I*s.diff(f,y))
def lap(f): return y**2*(s.diff(f,x,2)+s.diff(f,y,2))
f=s.Function('f')(x,y)
assert (U(V(f))-I*V(f)-lap(f)).expand()==0
assert (V(U(f))+I*U(f)-lap(f)).expand()==0
q=s.exp(2*pi*I*(x+I*y))
r=q/s.sqrt(y)
assert s.simplify(lap(r)/r-2*pi*y-s.Rational(3,4))==0
assert s.simplify(I*V(r)/r+4*pi*y+s.Rational(1,2))==0
# In the absence of background matching a frozen rescaling can violate (4).
z=s.symbols('z',positive=True)
assert s.diff((r/y)*z,z,2)==0 and s.simplify(lap(r))!=0

# In a WZ convention C4 + C2*(F-B2) + C0*(F-B2)^2/2.
# The wedge product commutes here. F5 = dC4 - C2 dB2.
a,b,B,C,F,H=s.symbols('a b B C F H',positive=True)
def W(B,C,F,H,x): return H+C*(F-B)+x*(F-B)**2/2
Bp=B/s.sqrt(a)
shift=W(Bp,C*s.sqrt(a)+b*Bp,F/s.sqrt(a),H+b*Bp**2/2,a*x+b)-W(B,C,F,H,x)
assert s.expand(shift-b*F**2/(2*a))==0
assert s.simplify((C*s.sqrt(a)+b*Bp-(a*(x+I*y)+b)*Bp)/s.sqrt(a*y)
                  -(C-(x+I*y)*B)/s.sqrt(y))==0

# External-leg transport with arbitrary hard scalar contact and derivative.
A,B,C,D=s.symbols('A B C D')
u,v=s.symbols('u v')
bare=(1+I*u-I*v)**2*(A+B*u+C*v+D*u*v)
def coeff(i,j):
    return bare.expand().coeff(u,i).coeff(v,j)
total=coeff(1,1)-2*I*coeff(0,1)+2*I*coeff(1,0)+(4+2)*A
assert s.expand(total-D)==0

# Trace-reverse the genuine 10D scalar stress; use a moving conserved current.
eta=s.diag(-1,*([1]*9))
t=s.symbols('t',positive=True)
p=s.Matrix([1,1,0,0]+[0]*6)
q0=t*s.Matrix([1,0,1,0]+[0]*6)
P0=p+q0
def dot(a,b): return (a.T*eta*b)[0]
S=p*q0.T+q0*p.T-eta*dot(p,q0)
Sbar=S-eta*(eta*S).trace()/8
assert Sbar==p*q0.T+q0*p.T
e1=s.Matrix([1,1+t,0,1]+[0]*6)
e2=s.Matrix([1,1,1,0]+[0]*6)
J=e1*e1.T+e2*e2.T
assert (P0.T*eta*J).expand()==s.zeros(1,10)
exchange=lambda T:s.cancel((eta*T*eta*J).trace()/dot(P0,P0))
assert exchange(Sbar)==t and exchange(S).limit(t,0)!=0
assert (S*eta*P0).expand()==s.zeros(10,1)
print('Ordered mixed graviton exchange',exchange(Sbar),'without trace reversal',exchange(S))

# Annulus cuts at M=1. 2 Im = cut, H=4 K, Im[-log(-s-i0)] = pi.
lam=4*pi**3
kappa2=pi*(8*pi**3)**2
open_log=4*lam**2/(16*pi)/(2*pi)
closed_log=4*kappa2/(64*pi**2)/(2*pi)
assert open_log==closed_log==2*pi**4
source=lap(-(open_log+closed_log)*s.log(y)/2).simplify()
disk=2*pi**5/3
assert source==2*pi**4 and source*pi/3==disk
assert s.simplify(lap(disk*y-source*s.log(y))-source)==0
k=s.symbols('k',integer=True,positive=True)
assert s.simplify(lap(q**k))==0
print('Cuts',open_log,closed_log,'source',source,'flux',source*pi/3)


# Test a multiplicative change held fixed under wave insertions.
beta=s.symbols('beta')
h=1+beta/s.sqrt(y)
def weight(r0,s0): return h**(r0+s0)
for r0 in range(4):
    for s0 in range(4):
        assert s.simplify(weight(r0,s0)*weight(2,1)-weight(r0+2,s0+1))==0
defect=s.simplify((h*lap(q)-lap(h*q))/(q*s.sqrt(y)))
assert s.simplify(defect+beta*(2*pi+s.Rational(3,4)/y))==0
assert s.simplify(-s.limit(defect,y,s.oo)/(2*pi))==beta
print('Frozen fugacity defect / (Q sqrt(y)):',defect)

# Signed correction from a measured residual in D375 or SWY normalisation.
def correction(X,delta,sw=False):
    return s.cancel((s.Rational(31,222)*X-delta)/((992 if sw else 3968)*2*pi))
for j in [0,1,-1,s.Rational(7,11)]:
    for offset in [0,s.Rational(3,8),-2]:
        X=(7936*pi*j+offset)*s.Rational(222,31)
        assert correction(X,offset)==j==correction(X/4,offset/4,True)
        assert s.simplify(-(-15*X+s.Rational(3330,31)*offset)/(852480*pi)-j)==0
assert s.simplify(correction(0,3968*(-2*pi*beta))-beta)==0
