import sympy as s
# Even 2-forms commute under wedge; degree 4 polynomial identity.
a,b,f,c,C2,C4=s.symbols('a b f c C2 C4')
W=C4-C2*(b+f)+a*(b+f)**2/2
Wp=W.subs({a:a+c,C2:C2+c*b,C4:C4+c*b*b/2}, simultaneous=True)
assert s.expand(Wp-W-c*f*f/2)==0
# IIB field-strength shift, d(B∧B)/2=B∧H.
H,dC2,dC4,B,C=s.symbols('H dC2 dC4 B C')
assert s.expand((dC2+c*H)-(a+c)*H-(dC2-a*H))==0
assert s.expand((dC4+c*B*H)-(C+c*B)*H-(dC4-C*H))==0
# Schur complement derivative for a constant modulus zero eigenvalue analytic family.
y=s.symbols('y', positive=True)
M=s.Matrix([[1/y,y],[y,y**3]])  # rank one with bottom Schur complement zero for all y
Schur=s.simplify(M[1,1]-M[1,0]/M[0,0]*M[0,1]); assert Schur==0 and s.diff(Schur,y)==0
# Modular weighted exact normalized soft derivative, t=sqrt(g).
t,A,w,k,p=s.symbols('t A w k p', positive=True)
H=t**(-2*p)*(1+A*t)
# y*∂y = -t/2*∂t
ratio=s.simplify(1-t*t*(w-t*s.diff(H,t)/(2*H))/(4*s.pi*k))
expected=1-(w+p)*t*t/(4*s.pi*k)+A*t**3/(8*s.pi*k*(1+A*t))
assert s.simplify(ratio-expected)==0
assert s.simplify(s.limit((ratio-1)/t,t,0))==0
# Fixed charge axion derivative exactly independent of unknown prefactor.
a=s.symbols('a', real=True)
F=s.exp(2*s.pi*s.I*k*a)*H
assert s.simplify(s.diff(F,a)/(2*s.pi*s.I*k*F)-1)==0
# Counterexample: small differentiability remainder can have derivative of order t.
# r(t)=t² sin(1/t³); y derivative normalized by 1/y -> t² * (-t/2 ∂t r) = (3/2)t cos(1/t³) − t⁴ sin.
r=t*t*s.sin(t**-3)
assert s.simplify(-t**3*s.diff(r,t)/2-(s.Rational(3,2)*t*s.cos(t**-3)-t**4*s.sin(t**-3)))==0
print('Passed WZ parabolic shift, invariant RR flux, Schur complement mass, exact modular soft ratio, fixed charge axion identity, derivative remainder negative control.')
