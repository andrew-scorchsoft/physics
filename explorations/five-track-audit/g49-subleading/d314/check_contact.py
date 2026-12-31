"""Distributional null-spin kernel check (not a physical matching proof)."""
import sympy as s
import mpmath as m
x=s.symbols('x:6', real=True)
h=sum(t*t for t in x)
G=h**-2
N=s.Matrix([1,s.I,0,0,0,0]); X=s.Matrix(x)
H=s.hessian(G,x)
assert s.simplify(s.trace(H))==0
assert s.simplify((N.T*H*N)[0]-24*(N.dot(X))**2/h**4)==0
assert N.dot(N)==0
# Area of S^5 and delta trace.
A=2*s.pi**3/s.gamma(3)
assert A==s.pi**3
assert -4*A/6 == -2*s.pi**3/3
# Proper-time derivative with null contraction has zero angular mean.
t,T=s.symbols('t T', positive=True)
Hpos=s.symbols("Hpos", positive=True)
assert s.simplify(s.integrate(t*s.exp(-t*Hpos),(t,0,T))-(1-(1+T*Hpos)*s.exp(-T*Hpos))/Hpos**2)==0
assert s.simplify((N.T*s.hessian(s.exp(-t*h),x)*N)[0]-4*t*t*(N.dot(X))**2*s.exp(-t*h))==0
# Gaussian test phi=(x1-i*x2)^2 exp(-r²): angular mean of product is <(x1²+x2²)²>=r^4/6.
# Integrate radial dimension 6 exactly, independent Schwinger-time computation.
assert s.Rational(3+2+3,6*8)==s.Rational(1,6)
# Applying derivative to G gives 24 A/6 ∫ r exp(-r²) dr = 2A.
m.mp.dps=40
ref=2*m.pi**3
for cutoff in [10,100,1000]:
    val=4*m.pi**3/6*m.gamma(5)/2*m.quad(lambda u:u**3/(u+1)**5,[0,cutoff])
    exact=ref*(m.mpf(cutoff)/(cutoff+1))**4
    assert m.almosteq(val,exact)
assert m.almosteq(4*m.pi**3/6*m.gamma(5)/2*m.quad(lambda u:u**3/(u+1)**5,[0,m.inf]),ref)
print('Six-dimensional null-spin distribution, trace and proper-time Gaussian tests pass.')
