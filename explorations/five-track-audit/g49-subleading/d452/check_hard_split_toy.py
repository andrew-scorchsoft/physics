import sympy as S
t,L=S.symbols('t L', real=True)
g=S.diag(-1,1,1,1)
def dot(x,y): return (x.T*g*y)[0]
p1=S.Matrix([1,1,0,0]);p2=S.Matrix([1,-1,0,0]);q=t*S.Matrix([1,0,1,0])
e1=S.Matrix([0,0,1,S.I]);e2=S.Matrix([0,0,1,-S.I])
assert dot(p1,p1)==dot(p2,p2)==dot(q,q)==0
assert dot(p1,e1)==dot(p2,e2)==dot(e1,e1)==dot(e2,e2)==0
P=-(p1+p2+q);K2=S.expand(dot(P,P));N=2*S.sqrt(1+t)
assert S.simplify(K2+N*N)==0
F12=-2*(dot(p1,p2)*dot(e1,e2)-dot(p1,e2)*dot(e2,p1))
assert F12==8
J1=S.I*N;J2=-dot(q,p1+p2)*2*F12
assert J2==32*t
C=S.simplify(J1*K2*J2)
assert S.simplify(C+256*S.I*t*(1+t)**S.Rational(3,2))==0
exchange=-(K2*J1)*K2**(-1)*(K2*J2)
assert S.simplify(C+exchange)==0
short=-(K2*J1)*((1-S.exp(-L*K2))/K2)*(K2*J2)
long=-(K2*J1)*(S.exp(-L*K2)/K2)*(K2*J2)
hard=S.simplify(C+short)
assert S.simplify(hard-S.exp(-L*K2)*C)==0
assert S.simplify(hard+long)==0
assert hard.subs(t,0)==0
assert S.simplify(S.diff(hard,t).subs(t,0)+256*S.I*S.exp(4*L))==0
assert S.diff(C,t).subs(t,0)==-256*S.I
r,s,M=S.symbols('r s M',positive=True)
rad=S.integrate(r**7/(r**2+s),(r,0,M))
target=M**6/6-s*M**4/4+s**2*M**2/2-s**3*S.log(1+M*M/s)/2
assert S.simplify(rad-target)==0
assert S.limit(s*rad,s,0,dir='+')==0
print('exact degree-seven hard soft slope, full contact/exchange cancellation, and LSZ radial fixture passed')
