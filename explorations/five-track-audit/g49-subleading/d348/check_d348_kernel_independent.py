import sympy as S
from math import factorial
x,u,j=S.symbols("x u j", positive=True)
# Direct truncated power series, independent of the derived falling-factorial expression.
exp=sum((j*S.sqrt(x)*u)**k/S.factorial(k) for k in range(5))
expected={(0,0):x*x/6-x+1,(1,0):2*x*x/3-2*x,(2,0):2*x*x-2*x,
          (3,0):4*x*x,(4,0):4*x*x,(0,1):10*x/3-6,
          (1,1):20*x/3,(2,1):20*x/3,(0,2):20}
def angular_coefficient(m,q,n):
    v=S.expand(exp*(j*S.sqrt(x)*u)**m*j**(2*q)).coeff(j,2*n)
    return S.simplify(S.integrate(v,(u,-1,1))/2)
# In the x-density for y_n one divides by actual angular leading coefficient
# and by Γ(n+2). r insertion changes baseline x^(n+1/2) to x^(n+1).
for (m,q),answer in expected.items():
    K=[]
    for n in range(3):
        a=angular_coefficient(m,q,n)
        K.append(S.simplify(a*S.factorial(2*n+1)/S.factorial(n+1)))
    actual=S.simplify(K[2]-2*K[1]+K[0])
    assert S.simplify(actual-answer)==0,(m,q,actual,answer)
# Independent Beta distribution: x~Gamma(n+2) and Z~Gamma(3)
# under y_n normalisation, v=x/(x+Z).
for n,answer in enumerate([0,0,S.Rational(1,98)]):
    a=S.Integer(n+2); b=S.Integer(3)
    E2=a*(a+1)/((a+b)*(a+b+1))
    E1=a/(a+b)
    value=S.simplify(E2-S.Rational(6,7)*E1+S.Rational(1,7))
    assert value==answer,(n,value,answer)
# Test w Hessian in real components, a>0,h>0.
aa,h=S.symbols("a h",positive=True)
w=S.Matrix(S.symbols("w0:4",real=True)); r0=(w.T*w)[0]
S0=h*r0+aa*r0**2
H=S.hessian(S0,list(w))
assert S.simplify(H-2*(h+2*aa*r0)*S.eye(4)-8*aa*w*w.T)==S.zeros(4)
assert S.simplify(H*w-2*(h+6*aa*r0)*w)==S.zeros(4,1)
assert S.simplify(H.det()-(2*(h+2*aa*r0))**3*(2*(h+6*aa*r0)))==0
print("PASS independent nine source jets, rational control (0,0,1/98), SWY Hessian eigenvalues.")
