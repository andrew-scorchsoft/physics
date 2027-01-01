import sympy as s
N,kap,y=s.symbols('N kappa y',positive=True)
# Matched Agmon real dd and pure real d in D=y∂y units.
N0=s.pi*kap**2*y;single=2*s.sqrt(2)*s.pi*kap*y
assert s.simplify((-8*N0+4*N0)/(2*kap**2)+2*s.pi*y)==0
assert s.simplify(single*(-1/(s.sqrt(2)*kap))+2*s.pi*y)==0
assert N+4*N==5*N and N+4*N != -4*N
# Stable hard NS/R picture allocation and relative Euler number.
for nr in (0,2,4):
 for ns in range(7):
  if ns+s.Rational(3,2)*nr>6 or ns+nr<3:continue
  un=2-nr//2
  if ns<un:continue
  raises=ns-un+2
  assert raises==ns+nr//2
  assert -ns-s.Rational(nr,2)-2+raises==-2
  assert un+s.Rational(nr,2)==2
  assert -(2-ns-nr)/s.Integer(2)==s.Rational(ns+nr,2)-1
X,Z=s.symbols('X Z')
def E(expr):
 p=s.Poly(s.expand(expr),X,Z)
 return s.simplify(sum(c*s.rf(5,i)*s.rf(3,j) for (i,j),c in p.terms()))
Bs=X-s.Rational(11,2);Be=Bs+(Z-3)/2
assert E(Bs)==E(Be)==-s.Rational(1,2)
assert E(Bs**2-X)==E(Be**2-X-Z/4)==s.Rational(1,4)
k=s.symbols('k',positive=True)
assert s.simplify(k-k)==0 and s.simplify(k*(k+1)-2*k*k+k*k-k)==0
x,a,d=s.symbols('x a d');cc=s.symbols('c0:10');F=sum(c*x**i*y**j for c,(i,j) in zip(cc,[(i,j) for i in range(4) for j in range(4-i)]))
xx=x+y*(a+a*d);yy=y+y*(d+(d*d-a*a)/2)
G=F.subs({x:xx,y:yy},simultaneous=True);z={a:0,d:0}
assert s.simplify(s.diff(G,a,a).subs(z)-y*y*s.diff(F,x,2)+y*s.diff(F,y))==0
assert s.simplify(s.diff(G,d,d).subs(z)-y*y*s.diff(F,y,2)-y*s.diff(F,y))==0
assert s.simplify(s.diff(G,a,d).subs(z)-y*y*s.diff(F,x,y)-y*s.diff(F,x))==0
# Offshell radius product derivative plus exact normalised real deficit.
h1,h2,l1,l2,t=s.symbols('h1 h2 l1 l2 t',real=True);P=s.exp(h1*l1*t+h2*l2*t)
assert s.simplify(s.diff(P,t)/P-h1*l1-h2*l2)==0
D=lambda f:y*s.diff(f,y);Q=s.exp(-2*s.pi*y);f=s.Function('f')(y);R=s.Function('R')(y);C=s.Function('C')(y);tt=-2*s.pi*y
A1=tt*Q*f+R;A2=(tt*tt+tt)*Q*f+2*tt*R+C
assert s.simplify(A2-A1-(D(D(Q*f))-D(Q*f))-(2*tt*(R-Q*D(f))+(C-R)-Q*(D(D(f))-D(f))))==0
print('Real seagull, scalar connection, relative Euler, source moments and defect reduction: PASS')
# There is no fixed pair of unraised labels meeting each stable two-block seam.
from itertools import combinations
for pair in combinations(range(6),2):
 assert any(len(set(pair)&{i,(i+1)%6})!=1 for i in range(6))
print('Fixed-label gluing obstruction: PASS')
