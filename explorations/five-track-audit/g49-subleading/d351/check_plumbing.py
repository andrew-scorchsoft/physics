"""D351 signed angular tests omit a common i."""
from math import atan, exp, tan, pi, log1p
from cmath import exp as cexp, log
from scipy.integrate import quad
import sympy as sp

def integ(f, a, b):
    return quad(f, a, b, epsabs=1e-13, epsrel=2e-12)[0]

def same(x, y, tol=2e-12):
    assert abs(x-y) < tol, (x, y)

q,r,a,b,d,x,X,Z=sp.symbols('q r alpha beta d x X Z', positive=True)
# d = exp(delta f). Inner NS disk Z, four-open disk X, global x.
assert sp.simplify(((a*x)*(-a/d/X)+q).subs(x,q*d*X/a**2))==0
assert sp.simplify(((b*X)*(-b/Z)+r).subs(X,r*Z/b**2))==0
assert sp.simplify(((-a/x)*(a*X)+q).subs(x,a**2*X/q))==0
u=-q*d/a**2
v=u*r/b**2
same(sp.simplify(sp.Matrix([u,v]).jacobian([q,r]).det()-u**2/q/b**2),0)
y=sp.Symbol('y')
assert sp.residue((v/(y-v)/y).subs(y,1/x)/x**2,x,0)==0

def M(t,phi):
    z=cexp(1j*phi)
    return (z-exp(t))/(z+exp(t))

def L(t,eta):
    if not eta:
        assert t!=0
        return 2*pi*(1 if t<0 else -1)
    d=(1-exp(t))/(1+exp(t))
    return 4*(atan(d*tan((pi-eta)/2))-atan(d*tan(eta/2)))

def test(T,b,delta,eta):
    def of_w(fun):
        return sum(integ(lambda s:b*fun(s*b),j,j+1) for j in [0,1])
    def A(w):
        r=max(0,w/b-1)
        return -T+delta*(1-r*r*(3-2*r))
    def derivative(w):
        r=max(0,w/b-1)
        return -6*delta*r*(1-r)/b
    def shifted(w):
        return integ(lambda t:L(t,eta),-T,A(w))
    def fan(w):
        def side(t):
            return -2*(M(t,pi-eta)-M(t,eta)).imag
        return integ(side,-T,A(w))/(1-w)
    for t in [-T,-T+delta,T]:
        same(L(t,eta),integ(lambda phi:2*M(t,phi).real,eta,pi-eta))
    H=of_w(lambda w:-shifted(w)/(1-w)**2)
    left=of_w(lambda w:-(1+w*derivative(w))*L(A(w),eta)/(1-w))
    right=of_w(lambda w:L(T,eta)/(1-w))
    base=(L(-T,eta)-L(T,eta))*log1p(-2*b)
    end=of_w(fan)
    same(H+left+right+end,base,1.e-14)
    if eta==0:
        same(base,4*pi*log1p(-2*b))
        same(H,-2*pi*of_w(lambda w:(A(w)+T)/(1-w)**2))
    print('eta, delta, H, V, side, V_ref',eta,delta,H,left+right,end,base)

for eta in (0.0,0.24,0.81):
    for delta in (0.0,0.61):
        test(4.,1.e-5,delta,eta)

for shift in (0.,0.61):
    for sign in (1,-1):
        def kernel(phi):
            z=cexp(sign*1j*phi)
            def P(t):
                return t-2*log(z+exp(t))
            return -sign*1j*(P(40)-P(-40+shift))
        value=integ(lambda x:kernel(x).real,0,pi)+1j*integ(lambda x:kernel(x).imag,0,pi)
        same(value,pi*pi+sign*1j*pi*shift)
print('PLUMBING checks passed')
