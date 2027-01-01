"""Independent checks: ghost divided difference and generic spinor current.
No gluing claim."""
import sympy as s
# Partial fractions and exact fibre primitive for generic quartic, no fixture.
a,u=s.symbols('a u')
c=s.symbols('c0:5')
F=sum(c[i]*a**i for i in range(5))
P=lambda a,u: sum(c[n]*(n*a**(n-1)/(a-u) if n else 0)-2*c[n]*a**n/(a-u)**2 for n in range(5))
assert s.cancel(P(a,u)-P(u,a)-c[3]*(a-u)-2*c[4]*(a*a-u*u))==0
# Direct on-rescaled-face formula, independent expanded coefficient.
delta,A,U,w,b=s.symbols('delta A U w b', nonzero=True)
g=(a-w)*a*(a-delta)*(a-b)
p=s.diff(g,a)/(a-u)-2*g/(a-u)**2
assert s.factor(s.limit(p.subs({a:delta*A,u:delta*U}),delta,0))==s.factor(w*b*((2*A-1)/(A-U)-2*A*(A-1)/(A-U)**2))
# Generic spinors including arbitrary common reference; gauge invariance of the limiting curl.
E=s.Matrix([[0,1],[-1,0]])
br=lambda p,q:(p.T*E*q)[0]
out=lambda a,b:a*b.T
r=s.Matrix(s.symbols('r0:2'))
l1=s.Matrix(s.symbols('l0:2')); l2=s.Matrix(s.symbols('m0:2'))
h1=s.Matrix(s.symbols('a0:2')); h2=s.Matrix(s.symbols('b0:2'))
A1,A2=br(r,l1),br(r,l2)
d=br(h1,h2)
k1,k2=out(l1,h1),out(l2,h2)
e1,e2=out(r,h1)/A1,out(r,h2)/A2
def dot(a,b):
    return s.expand(sum(E[i,j]*E[p,q]*a[i,p]*b[j,q] for i in range(2) for j in range(2) for p in range(2) for q in range(2)))/2
def J(e1,e2):
    return dot(e1,e2)*(k1-k2)+2*dot(e1,k2)*e2-2*dot(e2,k1)*e1
def simp(a): return s.cancel(a)
Z=J(e1,e2)
Q=k1+k2
target=d*out(r,h2/A1+h1/A2)
assert (Z-target).applyfunc(simp)==s.zeros(2)
assert simp(dot(Q,Z))==0
S=2*dot(k1,k2)
assert s.factor(S-br(l1,l2)*d)==0
# Arbitrary gauge additions change the current only by s-times-polarisation and a longitudinal term.
assert (J(k1,e2)+dot(e2,k1)*Q-S*e2).applyfunc(simp)==s.zeros(2)
assert (J(e1,k2)-dot(e1,k2)*Q+S*e1).applyfunc(simp)==s.zeros(2)
def curl(j):
    C=Q.T*E*j
    return (C+C.T)/2
assert curl(Q).applyfunc(simp)==s.zeros(2)
t=s.symbols('t',nonzero=True)
tab={l2[i]: t*l1[i] for i in range(2)}
Fdot=curl(Z).subs(tab).applyfunc(simp)
expected=-d*(out(h1,h1)/t+out(h1,h2)+out(h2,h1)+t*out(h2,h2))
assert (Fdot-expected).applyfunc(simp)==s.zeros(2)
# Select a dotted bivector and verify the finite ratio is reference-independent on this branch.
theta=s.Matrix([[s.Symbol('T11'),s.Symbol('T12')],[s.Symbol('T12'),s.Symbol('T22')]])
quot=(h1.T*theta*h2)[0]/d
# for opposite-root canonical spinors, arbitrary t and Cartan T, dimensionless finite source
fix={h1[0]:1,h1[1]:0,h2[0]:0,h2[1]:1,theta[0,0]:0,theta[1,1]:0}
cartan=s.Matrix([[0,1],[1,0]])
test=s.trace(cartan*Fdot)
assert s.factor((quot*test).subs(fix)+2*theta[0,1])==0
print("Generic quartic fibre-square, collision limit, YM current, gauge variation and finite chiral curl verified.")
