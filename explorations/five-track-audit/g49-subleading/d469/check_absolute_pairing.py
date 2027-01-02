import sympy as s
x,t,a=s.symbols('x t a',positive=True)
f1=(-6*t**4-48*t**3-1152*t*t+62208*t-373248)/(t**6-64*t**5-560*t**4+92160*t**3-933120*t*t-11943936*t-26873856)
f2=(t**4-16*t**3+1824*t*t+20736*t-62208)/(48*t**5+384*t**4-61440*t**3-497664*t*t-995328*t)
E1=(-9*x*x+9*x-4)/(288*x**3-576*x*x+288*x)
E2=(-9*x*x+9*x-4)/(288*x**3-288*x*x)
assert s.factor(E1+E2.subs(x,1-x))==0
E3=1/(32*(1-x));assert s.factor(E3.subs(x,1-x)-1/(32*x))==0
aL=16*a*t/((4*a*a-t)*(4*a*a+t));aR=(4*a*a-t)/(a*(4*a*a+t))
assert s.factor(((s.diff(aR,t)/aR-s.diff(aL,t)/aL)/32).subs(a,3)-(t+36)/(32*t*t-1152*t))==0
x0=16*a*a/(4*a*a+1)**2
# universal exact C^2 swaps cubic PCO sites
f2m=s.Matrix([[1,2*a],[-1,2*a]]);G=f2m*s.Matrix([[0,-t],[1,0]])*f2m.adjugate()
T=s.Matrix([[1,-G[0,0]/G[1,0]],[1,0]])
act=lambda M,z:s.cancel((M[0,0]*z+M[0,1])/(M[1,0]*z+M[1,1]))
X=16*a*a*t/(4*a*a+t)**2
C=lambda z:s.cancel(X*(z-1)/(z-X))
for p in [s.Rational(1,2),2,-1]:
 P,Q=act(T,p),act(T*G,p)
 assert s.factor(C(P)-Q)==0 and s.factor(C(Q)-P)==0
assert sum(1/(1-p) for p in [s.Rational(1,2),s.Integer(2),s.Integer(-1)])/3==s.Rational(1,2)
print("exact axis pairing and daughter orbit checks PASS")
