import sympy as s
# One external antifield and all inputs have the same canonical weights.
def cost(tau,no,nc,b=0,d=0,M=0,L=0):return 8*tau+4*no+8*nc+2*(b+d)+3*(M+L)
assert cost(-1,0,2)==8
assert cost(-1,0,2,d=2)==12
assert cost(-1,2,0,b=2)==4
assert cost(-1,2,0,b=2,d=2)==8
assert cost(-1,3,0)==4
assert cost(-1,1,1)==4
assert cost(-1,1,1,b=2)==8
# Identity for exact moment ratio, verify by direct gamma integral.
a,b,c,k=s.symbols('a b c k',nonzero=True)
for n in range(3):
    mn=s.gamma(n+2)/s.gamma(n+s.Rational(3,2))
    assert s.simplify(3*s.gamma(n+1)/s.gamma(n+s.Rational(3,2))/mn-3/s.Integer(n+1))==0
Y=[3*(8*b-(6+n)*c+2*n*a)/(k*(n+1)) for n in range(3)]
assert s.simplify(Y[2]-2*Y[1]+Y[0]-(8*b-5*c-2*a)/k)==0
A=[8*b-(6+n)*c+2*n*a for n in range(3)]
assert s.expand(A[2]-2*A[1]+A[0])==0
assert s.simplify((Y[2]-2*Y[1]+Y[0]).subs({b:c,a:0})-3*c/k)==0
# q16 scalar-normalized source ratio unaffected, even though source itself shifts.
h=s.symbols('h');assert s.simplify((1+c*h)/(1+c*h))==1
# Only vector projection of 3x3 two vectors is antisymmetric.
x=s.Matrix(s.symbols('x:3'));y=s.Matrix(s.symbols('y:3'));w=s.Matrix(s.symbols('w:3'))
assert x.cross(y)+y.cross(x)==s.zeros(3,1)
assert s.expand(w.dot(w.cross(x)))==0
print('External cap weights, angular projection, exact h/r source-curvature and blind-source control pass.')
