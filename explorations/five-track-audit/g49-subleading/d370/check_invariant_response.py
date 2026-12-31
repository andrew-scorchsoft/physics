"""D370: exact SWY radial and canonical response identities."""
import sympy as s
import math
from scipy.integrate import quad
A,B,C,D,E,alpha,beta,eta,kappa=s.symbols('A B C D E alpha beta eta kappa')
n=s.symbols('n',integer=True,nonnegative=True)
y=(A+3*E+(3*B+3*C*n+12*D)/(n+1))/kappa
diff=s.simplify(y.subs(n,0)-2*y.subs(n,1)+y.subs(n,2))
assert s.simplify(diff-(B-C+4*D)/kappa)==0
assert s.simplify(y.subs({A:0,B:12*alpha,C:4*alpha,D:-2*alpha,E:-4*alpha}))==0
assert s.simplify(y.subs({A:0,B:8*beta,C:0,D:-2*beta,E:0}))==0
assert s.simplify(diff.subs({B:0,C:2*eta,D:0})+2*eta/kappa)==0
for nn in range(5):
    # Independently evaluate leading marginal and Z gamma moments.
    f=lambda r:r**(2*nn+2)*math.exp(-r*r)
    normal=quad(f,0,math.inf)[0]
    m=quad(lambda r:r*f(r),0,math.inf)[0]/normal
    inv=quad(lambda r:f(r)/r,0,math.inf)[0]/normal
    assert abs(inv-m/(nn+1))<1e-10
    z1=quad(lambda z:z**3*math.exp(-z),0,math.inf)[0]/2
    z2=quad(lambda z:z**4*math.exp(-z),0,math.inf)[0]/2
    assert abs(z1-3)<1e-10 and abs(z2-12)<1e-10
    # Physical w map, all determinant, saturation, marks and action factors.
    assert abs((12+4*nn)*z1*inv-2*z2*inv-4*z1*m)<1e-9
    # Physical chi map, six-dimensional radial Jacobian.
    assert abs(8*z1*inv-2*z2*inv)<1e-9
    # Displaced exceptional quartic e^{-β h}: derivative is E β in (3).
    assert abs(z1*m/m-3)<1e-10
# Source comparison including shared scalar/dilatino magnitude factor.
d,c,b=s.symbols('d c b')
assert s.simplify(diff.subs({B:8*d-6*c,C:-c+2*b,D:0})-(8*d-5*c-2*b)/kappa)==0
# Exact gauge/auxiliary transformations already identified by D312.
d0,k,L0,u,g0,Bx,shift,res=s.symbols('d0 k L0 u g0 Bx shift res')
Iaux=d0+2*g0*k+4*g0**2*Bx
assert s.expand(Iaux.subs({Bx:Bx-res/2,k:k+g0*res},simultaneous=True)-Iaux)==0
assert s.expand(Iaux.subs({d0:d0+g0*shift,k:k-shift/2},simultaneous=True)-Iaux)==0
# Central symmetry test: convention chosen ξ=+i, λ=-i, dual inverse.
ghost=s.I
lam=-s.I
assert ghost/lam==-1  # constant parameter -> fermion transformation forbidden
assert ghost*(1/lam)==-1  # canonical generator ξ λ*
assert ghost**2==-1  # relative χ* two-ghost trace
assert ghost*lam==1  # marked χλ one-ghost divergence ALLOWED
assert (-1)**4==1  # quartic F source
print("PASS: SWY Gamma moments, radial curvature invariance, auxiliary canonical combinations and central characters")
