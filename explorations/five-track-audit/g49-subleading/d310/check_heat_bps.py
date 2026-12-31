"""Exact checks of the mixed-NS stub direction and BPS source-normal-form obstruction."""
import sympy as s
x,y,z,a,h,r,t,j,b,c,B,A=s.symbols('x y z a h r t j b c B A',real=True)
# Wirtinger complex Laplacian on radial w functions: L=r d²/dr²+2d/dr.
def L(f):return s.expand(r*s.diff(f,r,2)+2*s.diff(f,r))
# Bare top coefficient at fixed chi, leading small-r behaviour; no J needed.
f=r**4*s.exp(-h*r)
for m in range(1,4):
    f=L(f)
    poly=s.expand(f*s.exp(h*r)/r**(4-m));print('L^%d radial polynomial:'%m,s.factor(poly))
    assert poly.subs(h,0)==s.prod((4-k)*(5-k) for k in range(m))
# Diffusion equation on W-space: full P+Q gives exactly div grad(r exp(-a r²+J·W)).
X=s.Matrix(s.symbols('X0:3',real=True));J=s.Matrix(s.symbols('J0:3',real=True));R=s.sqrt(X.dot(X));Z=J.dot(X);K=J.dot(J)
G=s.exp(-a*R**2+Z)
D=s.simplify(sum(s.diff(R*G,v,2) for v in X)/G)
P=4*a*a*R**3-4*a*R+8/R-4*a*R*Z+2*Z/R+K*R
Q=-6*a*R-6/R
assert s.simplify(D-P-Q)==0
n=s.symbols('n',integer=True,nonnegative=True);N=2*n
# Divide expectation by <1/r>; values from exact gamma recursion.
PN=s.expand((N+4)*(N+2)-2*(N+1)*(N+2)+(N*N+3*N+8))
QN=-3*(N+2)-6
assert s.simplify(PN-3*(N+4))==0 and s.simplify(PN+QN)==0
# Scaled coefficient vector p0,p1,p2
AA,BB,CC,DD,EE,FF=-10,4,-4,2,1,2
assert (AA+2*BB+FF,AA+3*BB+2*CC+2*DD+2*EE,BB+2*CC+4*EE)==(0,0,0)
# Hopf identity: real Lap/4 on f(W(w)) = |w|² Lap_W f
u=s.Matrix(s.symbols('u0:4',real=True));W=s.Matrix([2*(u[0]*u[2]+u[1]*u[3]),2*(u[0]*u[3]-u[1]*u[2]),u[0]**2+u[1]**2-u[2]**2-u[3]**2]);R0=u.dot(u)
assert s.simplify(W.dot(W)-R0**2)==0
for i in range(3):
    assert s.simplify(sum(s.diff(W[i],v,2) for v in u))==0
    for k in range(3):assert s.simplify(sum(s.diff(W[i],v)*s.diff(W[k],v) for v in u)/4-(R0 if i==k else 0))==0
# BPS defect in canonical twist variable. Work with positive sqrt(t) through q.
q=s.symbols('q',positive=True)
V=-2*s.pi/q**2*(1-s.cos(q*j/(2*s.sqrt(s.pi))))
series=s.series(V,q,0,6).removeO();assert s.simplify(series+j*j/4-q*q*j**4/(192*s.pi)+q**4*j**6/(23040*s.pi**2))==0
# Arbitrary finite tension defect expansion in A/B: use rationalisation.
U,VV,e=s.symbols('U VV e',positive=True)
lim=s.limit(2*A*(U-VV)/(e+U+s.sqrt(e**2+2*e*VV+U**2)),e,0,dir='+');assert s.simplify(lim-A*(1-VV/U))==0
print('PASS: common W stub quotient, Hopf diffusion, nonuniform third derivative and exact BPS action expansion')
