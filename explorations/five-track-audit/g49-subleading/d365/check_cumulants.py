import sympy as s
X,Z,n,k=s.symbols("X Z n k", real=True)
a,b=s.symbols("a b", positive=True)
def mean(poly, ax=a, az=b):
    return s.expand(sum(c*s.rf(ax,i)*s.rf(az,j) for (i,j),c in s.Poly(s.expand(poly),X,Z).terms()))
# Fixed-Einstein separation SWY leading radial density: X,Z independent.
M=X+Z/2-k
direct=-k+Z/4
assert mean(M,a,b)==a+b/2-k
total=s.factor(mean(M*M+direct,a,b))
assert s.expand(total-(a+b/2-k)**2-(a+b/4-k+b/4)) == 0
assert mean(M*M,s.Rational(7,2),s.Integer(3)).subs(k,5)==s.Rational(17,4)
assert mean(direct,s.Rational(7,2),s.Integer(3)).subs(k,5)==-s.Rational(17,4)
# For arbitrary gamma shapes and desired y^-r scaling, k=a+b/2+r.
r=s.symbols("r", real=True)
assert s.factor(total.subs(k,a+b/2+r))==r*(r-1)
# canonical same-top geodesic, g(T)/g0 exactly affine.
T,B,y0=s.symbols('T B y0')
z=s.I*B*T/s.sqrt(2)
bar_delta=-2*s.I*y0/(1-z)+2*s.I*y0
assert s.simplify(bar_delta.series(T,0,3).removeO()-(s.sqrt(2)*B*y0*T+s.I*B**2*y0*T**2))==0
delta=(1-z)**r
assert s.simplify(s.diff(delta,T,2).subs(T,0)+B**2*r*(r-1)/2)==0
print("Independent gamma Ward cumulants and exact geodesic Taylor check passed.")
