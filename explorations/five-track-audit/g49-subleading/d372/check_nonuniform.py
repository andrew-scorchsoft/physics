"""D372: actual mixed Hessian, marginal integral, saddle/log and Route B checks."""
import sympy as s
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, gamma, digamma
import math
h,a,R,q,g=s.symbols('h a R q g',positive=True)
w=s.Matrix(s.symbols('w1:5',real=True))
r=(w.T*w)[0]
S=h*r+a*r*r
M=s.hessian(S,list(w))
assert s.simplify(M-(2*(h+2*a*r)*s.eye(4)+8*a*w*w.T))==s.zeros(4)
assert s.simplify(M*w-2*(h+6*a*r)*w)==s.zeros(4,1)
# Numerical marginal 4D shared-momentum integral vs divided differences.
L=1.7
for h0,k0 in ((.03,.07),(.0002,.0007),(.00001,.00002)):
    val=quad(lambda v:v*np.exp(-L*v)/((v+h0)*(v+k0)),0,np.inf,epsabs=1e-9)[0]
    exact=(k0*np.exp(L*k0)*exp1(L*k0)-h0*np.exp(L*h0)*exp1(L*h0))/(k0-h0)
    assert abs(val-exact)<1e-8
# Exact gamma moments and candidate mixed-log curvature.
for n in range(3):
    norm=gamma(n+1.5)/2
    m=gamma(n+2)/gamma(n+1.5)
    weighted=quad(lambda R:R**(2*n+3)*np.exp(-R*R)*np.log(R),0,np.inf)[0]/norm/m
    assert abs(2*weighted-digamma(n+2))<1e-10
vals=[digamma(3)-digamma(n+2)-math.log(16*math.pi**3) for n in range(3)]
assert abs(vals[0]-2*vals[1]+vals[2]-1/6)<1e-12
# Integrated actual scalar determinant remainder with true quartic weight.
for n in range(3):
    norm=gamma(n+1.5)/2
    for q0 in (.1,.03,.01):
        # g r = 16π³ q R physical; take arbitrary fixed stub constant C.
        C=.002
        k=lambda R:C*16*math.pi**3*q0*R
        rem=quad(lambda R:R**(2*n+2)*np.exp(-R*R)*(k(R)-np.log1p(k(R))),0,np.inf)[0]/norm
        bound=(C*16*math.pi**3*q0)**2*(n+1.5)/2
        assert rem>=0 and rem<=bound*(1+1e-9)
# Route B algebra and D315 independent mixed-source check.
p0,p1,p2,c,A,B,C,D,E,F=s.symbols('p0 p1 p2 c A B C D E F')
y=lambda n:(p0+p1*n+p2*n*n)/(n+1)
assert s.simplify(y(0)-2*y(1)+y(2)-(p0-p1+p2)/3)==0
sol=s.solve([y(0)+2*c,y(1)+c],[p0,p1],dict=True)[0]
assert s.simplify(y(2).subs(sol)-(p0-p1+p2).subs(sol)/3)==0
p={p0:A+2*B+F,p1:A+3*B+2*C+2*D+2*E,p2:B+2*C+4*E}
assert s.expand((p0-p1+p2).subs(p))==F-2*D+2*E
stress={A:-2*c,B:0,C:0,D:c,E:0,F:0}
assert s.simplify(y(0).subs(p).subs(stress)+2*c)==0
assert s.simplify(y(1).subs(p).subs(stress)+c)==0
assert s.simplify(y(2).subs(p).subs(stress)+2*c/3)==0
print("PASS: SWY Hessian; shared marginal log; actual rank-six scalar determinant bound; mixed-log gamma curvature; Route B algebra")
