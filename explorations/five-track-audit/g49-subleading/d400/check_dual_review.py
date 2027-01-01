"""Independent exact infinite-measure control for DUAL-PROTECTION."""
import math
import sympy as s
from scipy.integrate import quad
from scipy.special import beta, kve, gamma
r,alpha,a=s.symbols("r alpha a", positive=True)
E1=2*alpha/a; E2=4*alpha*(alpha+1)/a**2
Q1=-r*E1/2+a*E2/8+r*(r-1)/(2*a)
assert s.factor(Q1-(r-alpha)*(r-alpha-1)/(2*a))==0
# D_r Gamma(alpha)(2/a)^alpha = B(alpha,r-alpha) D_(r-alpha)
D=lambda R: s.pi*(a/2)**(R-1)/s.gamma(R)
assert s.simplify(s.expand_power_base(D(r)*s.gamma(alpha)*(2/a)**alpha/(s.beta(alpha,r-alpha)*D(r-alpha)),force=True).rewrite(s.gamma))==1

def kernel_scaled(R,q,M,y):
    b=y*math.sqrt(1+M/(q*q*y)); A=2*math.pi
    db=M/(q*q)/(1+b/y)
    return 2*math.sqrt(math.pi)*(y/q**2)**R*(A/(2*b))**(R-.5)*kve(R-.5,A*b)*math.exp(-A*db)/gamma(R)
for R,A in [(2.5,.7),(3.8,1.25),(2.2,.4)]:
    for u in [.3,1.8]:
        val=quad(lambda M:M**(A-1)*(1/u+M)**(-R),0,math.inf,epsabs=1e-10,epsrel=1e-10)[0]
        exact=beta(A,R-A)*u**(R-A)
        assert math.isclose(val,exact,rel_tol=1e-8)
    for q,y in [(1,.8),(3,2.2),(7,10.)]:
        val=quad(lambda M:M**(A-1)*kernel_scaled(R,q,M,y),0,math.inf,epsabs=1e-10,epsrel=1e-10,limit=300)[0]
        exact=beta(A,R-A)*kernel_scaled(R-A,q,0,y)
        assert math.isclose(val,exact,rel_tol=1e-7,abs_tol=1e-12),(R,A,q,y,val,exact)
print("exact infinite-mass seed and Q1 reduction, independently integrated q rows pass")
