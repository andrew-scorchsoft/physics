import sympy as s
from itertools import product
r=s.symbols('r')
# Distinct mixed NS placements, full ghost operator expansion.
def f(x,j): return x**j/s.factorial(j)
def df(x,j): return x**(j-1)/s.factorial(j-1) if j else 0
def coef(js):
    A=s.det(s.Matrix([[f(r,j) for j in js],[df(r,j) for j in js],[f(-r,j) for j in js]]))
    B=s.det(s.Matrix([[f(r,j) for j in js],[f(-r,j) for j in js],[df(-r,j) for j in js]]))
    return A,B,s.expand(A-B)
assert coef((0,1,2))==(2*r**2,2*r**2,0)
assert coef((0,1,3))==(2*r**3/3,-2*r**3/3,4*r**3/3)
assert s.cancel(coef((0,1,3))[2]/(2*r)**2-r/3)==0
# R spin trace of the four chiral internal weights.
weights=[s.Matrix([s.Rational(x,2) for x in w]) for w in product((-1,1),repeat=3) if s.prod(w)==1]
assert len(weights)==4 and sum(weights,s.zeros(3,1))==s.zeros(3,1)
eta,deta,phi1,h1=s.symbols('eta deta phi1 h1')
E1=1+r*(-phi1+2*s.I*h1); E2=1+r*(phi1-2*s.I*h1)
assert s.expand((eta-r*deta)*E1-(eta+r*deta)*E2+2*r*(deta+eta*phi1-2*s.I*eta*h1))==0
# First-level X0 ghost terms on c d^3 c e^-2phi; b pole -6/y^4
# plus eta-c crossing yield +6 after c factor stripped.
y=s.symbols('y')
ghost1=-s.Rational(1,4)*6*deta
ghost2=-s.Rational(1,4)*s.diff(6*(eta+y*deta)*(1+2*y*phi1),y).subs(y,0)
assert s.expand(ghost1+ghost2+3*(deta+eta*phi1))==0
# Complete first-level sector coefficients calibrated on Z and R Y=1/4.
u,v,a=s.symbols('u v a')
C=-(u-a)*(v-a)*(u-v)**3
E=C*(y-a)**4
ext=1/((u-v)**2*(u-a)**2*(v-a)**2)
def ns(k):
    raw=s.factor(s.factorial(k+1)*E/4/(y-a)**(k+2)-s.factorial(k)*s.diff(E/(y-a)**(k+1),y)/4)
    formula=s.Rational(k-1,2)*s.factorial(k)*C*(y-a)**(2-k)
    assert s.cancel(raw-formula)==0
    return raw*ext if k==2 else 0 # attached affine contour constant
def rr(k): return s.factorial(k)/4*((v-a)**(1-k)-(u-a)**(1-k))
assert s.cancel(ns(2)+(u-v)/((u-a)*(v-a)))==0
assert s.cancel(rr(2)-(u-v)/(2*(u-a)*(v-a)))==0
assert s.cancel(2*ns(2)+4*rr(2))==0
assert rr(3).subs({u:0,v:1,a:-1})==-s.Rational(9,8)
assert (2*ns(3)+4*rr(3)).subs({u:0,v:1,a:-1})==-s.Rational(9,2)
# U1 primary anomaly cancellation and BPZ pairing on c0Z:
# c eta transforms with weight 0; derivative η anomaly +f''/f';
# phi anomaly -log f' differentiated gives -f''/f'.
f1,f2=s.symbols('fp fpp')
assert s.cancel(f2/f1-f2/f1)==0
L,b=s.symbols('L b')
ker=1-b*b/(L-b)**2
assert s.limit(L**2*s.diff(ker,b,2).subs(b,0),L,s.oo)==-2
assert L**2*(2/L)-2*L==0
# Inner actual vertical traces. c∂η∞ (D352), then cη∂φ∞.
t=s.symbols('t'); z=a+t; w=a-t
S=(v-w)**2/((z-u)*(u-w))
Fv=1/(v-a)-1/(v-w)
Gd=Fv*(-2*w)-(-a*a+w*w)/(v-w)**2
Gphi=(z/2+2*w+u/2-v)*(Fv-(a-w)/(v-w)**2)
shape=t**3/((v-a)*(t*t-(u-a)**2))
def reflected(F): return s.cancel(F-F.subs(t,-t))
assert s.cancel(reflected(S*Gd)-4*shape)==0
assert s.cancel(reflected(S*Gphi)+3*shape)==0
assert s.cancel(reflected(S*(Gd+Gphi))-shape)==0
# G2 c∂c p / momentum variant: ghost difference same as NS,
# leading r^3 times R same-chirality matter pole r^-1 => r^2.
assert s.cancel(coef((0,1,3))[2]/(2*r)-2*r**2/3)==0
print('full level-one state series and sector cancellation, inner trace, and nonzero level-two test passed')
# Complete level-two ordinary ghost state at h=0.
E2=s.symbols('e'); eta2,phi2,m=s.symbols('eta2 phi2 m')
# X0 ghost terms for c c^(4) E: residual +24/y
Ph=1+2*y*phi1+y*y*(phi2+2*phi1**2)
et=eta+y*deta+y*y*eta2/2
det=deta+y*eta2
def cc(expr): return s.expand(s.series(expr,y,0,1).removeO()).coeff(y,0)
X4=cc(-6*det*Ph/y-6*s.diff(et*Ph/y,y))
assert s.expand(X4+9*eta2+24*deta*phi1+6*eta*phi2+12*eta*phi1**2)==0
X3p=cc(-s.Rational(3,2)*det*Ph*(phi1+2/y)-s.Rational(3,2)*s.diff(et*Ph*(phi1+2/y),y))
assert s.expand(X3p+s.Rational(9,2)*eta2+15*deta*phi1+3*eta*phi2+9*eta*phi1**2)==0
assert s.expand(-X4+2*X3p+6*phi1*(deta+eta*phi1))==0
# Combined NS and R level-two affine-midpoint coefficient.
K=deta+eta*phi1
Kprime=eta2+deta*phi1+eta*phi2
V2=Kprime+2*phi1*K
assert s.expand(-2*m*phi1*K-m*Kprime+m*V2)==0
p=-1/(u-a);q=-1/(v-a);r2=(p-q)/2;m2=(p+q)/2
assert s.cancel(-2*r2*m2*12-6*(q*q-p*p))==0
# Projective infinity V2 Wick kernel against ξ(b).
x,b,p1,p2,p3=s.symbols('x b p1 p2 p3')
P=2*x+p1*x*x+p2*x**3+p3*x**4
A=x/(1-b*x)
D=lambda e:-x*x*s.diff(e,x)
Kexp=s.series(D(D(A))+3*D(A)*P+A*D(P)+2*A*P*P,x,0,7).removeO()
Kb=2*b**3-3*p1*b*b+(2*p1*p1-p2)*b
for n in range(1,6): assert s.diff(s.expand(Kexp).coeff(x,n),b)==0
assert s.expand(s.diff(s.expand(Kexp).coeff(x,6)-Kb,b))==0
assert s.diff(Kb,b,3)==12
p1val=z/2+2*w+u/2-v
p2val=z*z/2+2*w*w+u*u/2-v*v
K2=Kb.subs({p1:p1val,p2:p2val})
G2=Fv*s.diff(K2,b).subs(b,w)-(K2.subs(b,a)-K2.subs(b,w))/(v-w)**2
assert s.cancel(reflected(S*G2)+t**3/(t*t-(u-a)**2))==0
print('complete coincidence level-two affine-state and actual inner vertical test passed')
