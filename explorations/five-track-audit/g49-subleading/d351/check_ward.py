"""Projected DD translation, cut derivative, and both integrated rows."""
import sympy as s

y,t,v,p,b,q=s.symbols('y t v p b q', positive=True)
def X(E):
    return s.factor(E/(2*(y-t)**3)-s.diff(E/(y-t)**2,y)/4)
E=(y-t)**4*(y-v)*y*p/(y*(y-p))
assert s.factor(X(E.subs(p,t))-(t-v)*t/4)==0
assert X(E.subs(p,v))==0
assert s.factor(X((y-t)**3*v*t*(v-t))-v*t*(v-t)/4)==0
# MSV parity ratio after summing over the two relabellings.
assert [sum([(-1)**i,-(-1)**(1-i)])//2 for i in [0,1]]==[1,-1]
assert s.simplify(s.diff(s.log(1-b),b)*b+b/(1-b))==0
assert s.simplify(-s.diff(s.log(1-b*q),q)-b/(1-b*q))==0
assert s.limit(b*q/(1-b*q),q,0)==0
print("DD translation and integrated cut derivative pass")

# The saturated radial density is proportional to r^(2n+2) exp(-r^2).
def moment(n,k):
    return s.gamma(s.Rational(2*n+3+k,2))/s.gamma(n+s.Rational(3,2))
m=[moment(n,1) for n in range(3)]
assert s.simplify(m[2]-16/(5*s.sqrt(s.pi)))==0
# Z=Hr has density Z^2 exp(-Z)/2 under the conditional average.
H=s.Matrix([s.simplify(3*moment(n,-1)/m[n]) for n in range(3)])
assert H==s.Matrix([3,s.Rational(3,2),1])
curvature=s.Matrix([1,-2,1])
stationary=s.Matrix([1,-4,3])/3
assert curvature.dot(H)==1 and stationary.dot(H)==0
bd,c,g=s.symbols('b_d c gamma')
shift=s.Matrix([8*bd-(6+n)*c+2*n*g for n in range(3)])
assert s.expand(curvature.dot(shift))==0
assert s.expand(stationary.dot(shift)-2*(2*g-c)/3)==0
a,d,P,q=s.symbols('da db P1 q')
assert s.expand(3*(q+2*a)-2*(P+a+2*d)-(3*q-2*P+4*(a-d)))==0
print("m =",m,"H/m =",H.T,"affine stationary change =",s.factor(stationary.dot(shift)))
