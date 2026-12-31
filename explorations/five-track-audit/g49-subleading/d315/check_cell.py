"""DD endpoint transport. Conventions in CELL.md."""
import sympy as s
I=s.I
y,z,t,x,u,q=s.symbols("y z t x u q")
a,B,A=s.symbols("a B alpha",positive=True)
M=s.Matrix([[1/(y-c),c*c,c,1] for c in [z,t,x,u]])
bc=s.factor(s.diff(M.det(method="berkowitz"),u).subs(u,x))
phi=(y-z)**2*(y-t)**2*(y-x)**4/((z-t)*(z-x)**2*(t-x)**2)
wit=s.cancel(bc*phi/(y-x)**2)
assert s.expand(wit+(y-t)*(y-z))==0
G=s.factor(-s.diff(wit,y)/4+wit/(2*(y-x)))
assert s.cancel(G-(z+t-2*x)/4+(x-z)*(x-t)/(2*(y-x)))==0
G0=s.cancel(G.subs({x:0,z:I,t:-I}))
loc=a*u/(1-B*u)
assert s.cancel(G0.subs(y,loc)+1/(2*a*u)-B/(2*a))==0
def move(start,end,still):
    D=y*(y-t)*(y-z)
    f=1/(y-start)-1/(y-end)
    return s.cancel((-(D*s.diff(f,y)+s.diff(D*f,y))/4).subs(y,still))
Y=s.Symbol("Y")
for p,r in [(z,t),(t,z)]:
    assert s.cancel(move(p,0,r)+move(r,Y,0)+z*t/(4*Y))==0
def f(w):
    return (w-2*A)/(w+2*A)
Z,T=f(q*(I*a-B)),f(q*(-I*a-B))
assert s.simplify(s.diff(s.log(Z/T),q,2).subs(q,0))==0
def coeff(Y):
    return s.cancel(-Z*T/(4*Y)*2*I/(Z-T))
ref=(coeff(Z)+coeff(T))/2
delta=s.cancel(coeff(f(-q/u))-ref)
c0=s.cancel(delta.subs(q,0))
assert s.cancel(c0-G0.subs(y,loc)/2)==0
assert c0.expand().coeff(u,0)==B/(4*a)
for aa,bb,alpha in [(2,1,5),(3,2,7),(5,-1,9)]:
    ratio=s.cancel(delta.subs({a:aa,B:bb,A:alpha,u:s.Rational(2,9)}))
    assert s.limit(ratio,q,0)==s.Rational(2*bb-9,8*aa)
print("DD finite difference / pure matter =",c0,"contour constant B/(4a)")
print("a=3 B=2: matched 0, unmatched sew",s.Rational(2,12))
eye=s.eye(10); k=eye[:,0]+I*eye[:,4]; ell=(eye[:,0]-I*eye[:,4])/2
E=eye-k*ell.T-ell*k.T
assert E*k==s.zeros(10,1) and s.trace(E)==8
for R in [-eye,s.diag(*([1]*4+[-1]*6))]:
    C=E*R
    assert C==C.T
Q=s.Symbol('Q'); X=s.Symbol('X')
p=s.Poly((1+3*X)*(1+Q-Q*X),X)
v=-(1+Q)/2
ratio=sum(p.nth(i)*s.rf(v,i)/s.rf(v-s.S.Half,i) for i in range(3))/2
assert s.cancel(ratio-4*v/(v-s.S.Half))==0
assert s.simplify(4*s.sqrt(s.pi)*s.gamma(s.S.Half))==4*s.pi
for n in range(3):
    for power,expect in [(1,1),(3,n+2),(-1,s.Rational(1,n+1))]:
        assert s.gamma(n+s.Rational(3+power,2))/s.gamma(n+2)==expect
print("Screen symmetry, Beta recursion, I'(0)=4π, Gamma normalisation OK")
p,d,r=s.symbols('p d r', nonzero=True)
phase=s.exp(-d**2*p/(4*r))
assert s.simplify(s.diff(phase,d)/(-I*p)+I*d*phase/(2*r))==0
print("isolated transverse-pole finite phase passes")
