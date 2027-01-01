"""Independent D391 theta review: Poisson scaling, saddle transition and corner limit."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc
import sympy as s
from numpy.polynomial.legendre import leggauss

# Independent algebra in physical edge variables and fixed-rank face coordinates.
a,b,c,A,X,Z,t=s.symbols('a b c A X Z t', positive=True)
S=s.Matrix([[a+c,c],[c,b+c]])
v=s.Matrix([1,0])
excess=(v.T*S*v)[0]+(v.T*S.inv()*v)[0]-2
U=s.Matrix([[A,c],[c,b+c]])
assert s.simplify(excess.subs(a,A-c)-(A+1/A-2+c**2/(A**2*(b+c-c**2/A))))==0
g=b*c/(b+c)
# Reconstructed derivative weight when collapsed edge a is uncut:
W=a/(a+g)*(S.det())**-2
assert s.simplify(s.diff(W,a).subs(a,0).subs(c,1)-(1+b)/b**3)==0
# Compact fixed-(A,B) saddle expansion, 1/sqrt(y)=t.
B=s.symbols('B',positive=True)
E=A+1/A-2+c**2/(A**2*(B-c*c/A))
series=s.series(E.subs({A:1+t*X,c:t*Z})/t**2,t,0,2).removeO().expand()
assert s.simplify(series-(X**2+Z**2/B+t*(-X**3-2*X*Z**2/B)))==0

# Critical cutoff a0=1 + eta/sqrt(y).  Use t=1/sqrt(b) to compactify neutral integral.
def transition(eta):
    def integrand(v):
        def f(X):
            return math.exp(-math.pi*X*X)*(-math.expm1(-math.pi*(X-eta)**2*v*v))
        return (1+v*v)*quad(f,eta,np.inf,epsabs=1e-10)[0]
    return 4/math.pi*quad(integrand,0,1,epsabs=1e-10)[0]
expected=(8/3-math.sqrt(2)-math.asinh(1))/math.pi
assert abs(transition(0)-expected)<1e-9
etas=(-8,-2,-1,0,1,2,8)
values=[transition(x) for x in etas]
assert all(values[i]>values[i+1] for i in range(len(values)-1))
assert values[0]<16/(3*math.pi) and values[0]>1.5
assert values[-1]<1e-15

# Direct non-asymptotic, four signed branch contribution on compact neutral [1,R].
# No Taylor-expanded integrand in the numerical integration.
nodes,weights=leggauss(100)
def gl(lo,hi):
    return (lo+hi)/2+(hi-lo)/2*nodes,(hi-lo)/2*weights
def branch(y,eta=0,R=3):
    sy=math.sqrt(y); a0=1+eta/sy
    xs,ws=gl(eta,8)
    ds,dw=gl(a0,R)
    total=0.
    for x,wx in zip(xs,ws):
        A=1+x/sy
        zs,zw=gl(0,x-eta)
        u=zs[:,None]/sy;c=A-u;d=ds[None,:]
        sig=d+u-u*u/A;g=c*d/(c+d)
        W=u/(u+g)*(A*sig)**(-2.5)
        E=x*x/A+(zs[:,None]/A)**2/sig
        total+=wx*np.sum(zw[:,None]*dw[None,:]*(sy*W)*np.exp(-math.pi*E))
    return 4*total
def compact_transition(eta,R):
    def integrand(d):
        return (1+d)*d**-2.5*quad(lambda X:math.exp(-math.pi*X*X)*(-math.expm1(-math.pi*(X-eta)**2/d)),eta,np.inf)[0]
    return 2/math.pi*quad(integrand,1,R)[0]
for eta in (-.5,0,.5):
    target=compact_transition(eta,3)
    vs=[branch(y,eta,3) for y in (500,2000,8000,32000,128000)]
    assert abs(vs[-1]/target-1)<.006,(eta,vs,target)
    print('compact cutoff',eta,'direct=',vs,'limit=',target)

# Rank-one corner, all integer neutral components m. Exact identity before scaling.
m=s.symbols('m',integer=True)
n=s.Matrix([1,m]);d=s.Matrix([1,0])
Ae=a+b*c/(b+c)
E0=(n.T*S*n)[0]+(d.T*S.inv()*d)[0]-2
assert s.cancel(E0-(Ae+1/Ae-2+(b+c)*(m+c/(b+c))**2))==0
assert s.simplify(S.det()-(b+c)*Ae)==0
# After rescaling b=B/y,c=C/y and Ae=1+X/sqrt(y), rate exact.
H,Y=s.symbols('H Y',positive=True)
sub={b:B/Y,c:H/Y,a:1+X/s.sqrt(Y)-B*H/(Y*(B+H))}
target=X**2/(1+X/s.sqrt(Y))+(B+H)*(m+H/(B+H))**2
assert s.simplify(Y*E0.subs(sub)-target)==0
# Explicit prefactor limit for uncut charged corner vs inner charged corner.
W_charged_outer=a/(a+b*c/(b+c))
W_charged_inner=b/(b+a*c/(a+c))
assert s.limit(W_charged_outer.subs(sub),Y,s.oo)==1
assert s.limit(W_charged_inner.subs(sub),Y,s.oo)==B/(B+H)
print('transition coefficients:', list(zip(etas,values)), 'exact threshold:', expected)
print('independent theta review checks passed')
