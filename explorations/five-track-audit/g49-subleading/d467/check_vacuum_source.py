"""Exact local closed-source geometry/ghost diagnostics, not a full string mass."""
import sympy as S
from itertools import product
I=S.I; x=S.symbols('x')
G=(1+x)*2**(-x)*S.sqrt(S.pi)*S.gamma((-1-x)/2)/S.gamma(-x/2)
assert S.simplify(S.limit(G/x,x,0)-S.pi)==0
assert S.simplify(S.limit((G-S.pi*x)/x**2,x,0))==0
assert S.simplify(G.subs(x,-2)+4*S.pi)==0

# Exact plumbing maps and their closed local jets, at y=i.
Q,A,bc=S.symbols('Q A bc', positive=True)
y=S.symbols('y')
for sig in (1,-1):
    F=(A*y-Q)/(A*y+Q) if sig==1 else -(A*y+Q)/(A*y-Q)
    z=S.factor(F.subs(y,I)); w=S.conjugate(z)
    a=bc*S.diff(F,y).subs(y,I)
    B=(S.diff(F,y,2)/(2*S.diff(F,y)**2)).subs(y,I)
    sinth=S.simplify((z-w)/(2*I))
    assert S.simplify(z*w-1)==0
    assert S.simplify(a*S.conjugate(a)-bc**2*sinth**2)==0
    assert S.simplify(a+sig*bc*z*sinth)==0
    assert S.simplify(B*(z-w)-(1+sig*w))==0
    assert S.simplify(S.limit(B*(z-w),Q,0)-2)==0
# beta integrand and one-sided vertical derivatives (normalization fixed common).
t=S.symbols('t', real=True)
# z=e^(it), cot(t/2)=i(z+1)/(z-1), Aang=1/(1-cos(t))
Z=S.symbols('Z',nonzero=True)
Aang=-2*Z/(Z-1)**2
for sig in (1,-1):
    V=-Z**sig*I*(Z+1)/(Z-1)
    assert S.factor(Aang-I*Z*S.diff(V,Z)+Z**sig)==0
    assert S.integrate(S.exp(2*sig*I*t),(t,0,S.pi))==0
assert S.integrate(S.cos(t),(t,0,S.pi))==0

# Transported ghost c∂ξ U OPE: Schiffer derivative cancellation.
th=S.symbols('th',real=True)
a,b,z,w=[S.Function(n)(th) for n in ('a','b','z','w')]
B=b/a**2
v1=S.diff(a,th)/a
v2=2*(S.diff(b,th)/a**2-b*S.diff(a,th)/a**3)
C2=v2*(z-w)
C1=v1*(z-w)-S.diff(z,th)+S.diff(w,th)
assert S.simplify(-C2/2+B*C1+S.diff(B*(z-w),th))==0

# Pure ghost scalar + ξ¹ exact Wick/PCO source. D314 bc function.
y,z,w,p,e=S.symbols('y z w p e')
C=-(p-w)**2*(z-w)*(p-z)**2/((y-w)*(y-p)**2*(y-z))
Phi=(y-w)**4*(y-p)**4/(w-p)**4
E=1/((z-w)**2*(e-p)**2)-1/((z-p)**2*(e-w)**2)
G=-S.Rational(1,4)*(S.diff(Phi*C,y)*E+2*Phi*C*S.diff(E,e))
G=G.subs(e,y)
H=S.factor(G.subs({z:I,w:-I,p:0}))
assert S.simplify(H+(2*y*y+I*y-1)/(4*y*(y-I)))==0
u=S.symbols('u')
for sig in (1,-1):
    H=S.factor(G.subs({z:sig*I,w:-sig*I,p:0}))
    for endpoint in (I,-I):
        assert S.residue(H.subs(y,endpoint+u)/u,u,0)==-S.Rational(1,4)

# Codimension-six Gaussian and retained coupling grades.
L=S.symbols('L',positive=True)
q=S.symbols('q',positive=True)
area5=S.pi**3
measure=area5/(2*S.pi)**6
assert S.simplify(measure*S.integrate(q**5*S.exp(-L*q*q),(q,0,S.oo))-1/(64*S.pi**3*L**3))==0
assert S.simplify(measure*S.integrate(q**3*S.exp(-L*q*q),(q,0,S.oo))-1/(128*S.pi**3*L**2))==0
assert 4-2==2
for n0,target in ((4,10),(6,12),(8,14)):
    assert n0+8>target
print('B.1 exact radii/jet, angular/vertical identities, ghost Schiffer and auxiliary Wick, Gaussian/power checks passed')
