import sympy as s

x, e, j, a, b, c, d = s.symbols('x e j a b c d', real=True)
# Arbitrary one-dimensional h-dependent density and 2x2 odd frame
rho = 2+x*x
A = 1+x*x
T = s.diag(1+x, 2+x*x)
X = x+x**3
J = rho*A*T.det()/s.diff(X,x)

# Infinitesimal coordinate change: old x = x+e u, old odd=R new odd
u = x*x
R = s.diag(1+e*a*x,1+e*b*x*x)
old = x+e*u
rho2 = rho.subs(x,old)*s.diff(old,x)/R.det()
A2 = A.subs(x,old)
T2 = T.subs(x,old)*R
X2 = X.subs(x,old)
J2 = rho2*A2*T2.det()/s.diff(X2,x)
assert s.simplify(s.diff(J2,e).subs(e,0)/J-u*s.diff(s.log(J),x)) == 0

# Scalar-response division
D = s.Matrix([[2+e*a,1+e*b],[e*c,3+e*d]])
C = s.diag(5+e*c,7+e*d)
T = C.inv()*D
assert s.simplify(s.trace(T.subs(e,0).inv()*T.diff(e).subs(e,0))-
                  s.trace(D.subs(e,0).inv()*D.diff(e).subs(e,0))+
                  s.trace(C.subs(e,0).inv()*C.diff(e).subs(e,0))) == 0

# Odd antifield derivative is coefficient extraction, here F=j* j h(x).
# Delta_s(F Z_e) at j=j*=0 is d/dj(j h Z_e).
Z = s.exp(e*x*x)
assert s.simplify(s.diff(j*x*x*Z,j).subs(j,0)-s.diff(Z,e)) == 0
assert s.simplify(s.diff(Z,e).subs(e,0)-x*x) == 0
print("calibrated coordinate and scalar marks, exterior antifield flow: PASS")
