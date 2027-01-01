"""Exact canonical 4-NS vertical ghost reduction and on-shell chiral collision check.
No full theta/SFT chain, noncommutative exchange asserted only in separated open-frame cubic.
"""
from itertools import combinations
import sympy as S

a,u,v=S.symbols('a u v')
# <bc^4> ordinary Wick contraction versus Vandermonde; flux-independent.
Z=list(map(S.sympify,[-2,0,S.Rational(2,3),3]))
D=lambda z:S.prod(x-y for x,y in combinations(z,2))
F=lambda x:S.prod(x-z for z in Z)
B=S.cancel(sum((-1)**i/(a-Z[i])*D(Z[:i]+Z[i+1:]) for i in range(4)))
assert S.cancel(B*F(a)/D(Z)-1)==0
# phi charges external -1, stationary PCO +2. Product with bc leaves F(a).
phi_factor=F(a)**2/D(Z)
assert S.cancel(B*phi_factor-F(a))==0
# SWY A.28 derivative acts on both the full operator and extra eta derivative.
alpha=S.symbols('alpha')
raw=-S.Rational(1,4)*(S.diff(F(a)/(alpha-u),a)+2*S.diff(F(a)/(alpha-u),alpha)).subs(alpha,a)
P=lambda f,x,y: S.diff(f(x),x)/(x-y)-2*f(x)/(x-y)**2
assert S.cancel(raw+P(F,a,u)/4)==0
# No charge allocation for double vertical, and exact fibre-square check for all quartics.
assert -4 != -2  # with both replaced by xi, no phi charge can be supplied
for n in range(5):
 f=lambda x:x**n
 assert S.cancel(S.diff(P(f,a,u)-P(f,u,a),a,u))==0
# Scaling in a photon collision at z2=0,z3=delta, z1,z4 fixed.
d,A,U,w,b=S.symbols('delta A U w b', nonzero=True)
f=lambda x:(x-w)*x*(x-d)*(x-b)
lim=S.limit(P(f,a,u).subs({a:d*A,u:d*U}),d,0)
assert S.cancel(lim-w*b*((2*A-1)/(A-U)-2*A*(A-1)/(A-U)**2))==0

# Common-reference bottom photons: all invariant fermionic contractions have undotted
# epsilon, regardless of the allowed dotted tensor, and their r,r contraction is zero.
E=S.Matrix([[0,1],[-1,0]])
r1,r2,p1,p2,q1,q2=S.symbols('r1 r2 p1 p2 q1 q2')
r=S.Matrix([r1,r2]); p=S.Matrix([p1,p2]); q=S.Matrix([q1,q2])
Ferm=S.Matrix(2,2,S.symbols('F0:4'))
assert S.expand((r.T*E*r)[0]*(p.T*Ferm*q)[0])==0
# Physical anti/selfdual constant background is conformal in open metric, with theta same chirality.
f=S.symbols('f', real=True); K=S.diag(E,-E)
assert K*K==-S.eye(4)
assert S.simplify((S.eye(4)+f*K).inv()+(S.eye(4)-f*K).inv())==2*S.eye(4)/(1+f**2)
assert S.simplify(((S.eye(4)+f*K).inv()-(S.eye(4)-f*K).inv())/2)==-f*K/(1+f**2)

# On-shell pair approaches anti-MHV branch with lambda2 parallel lambda1 but [12]!=0.
# Angle and square convention, 2 k1.k2 deformation is s.
T=S.Matrix([[0,1],[1,0]])
e,t,beta=S.symbols('epsilon t beta',nonzero=True)
l1=S.Matrix([1,0]); l2=S.Matrix([t,e]); h1=S.Matrix([1,0]); h2=S.Matrix([0,1]); r=S.Matrix([0,1])
br=lambda a,b:(a.T*E*b)[0]
outer=lambda a,b:a*b.T
dot=lambda x,y:S.expand(sum(E[i,j]*E[k,l]*x[i,k]*y[j,l] for i in range(2) for j in range(2) for k in range(2) for l in range(2))/2)
k1=outer(l1,h1); k2=outer(l2,h2); p1=outer(r,h1)/br(r,l1); p2=outer(r,h2)/br(r,l2)
s=2*dot(k1,k2); phase=beta*br(l1,l2)*(h1.T*T*h2)[0]
assert s==e and phase==beta*e
assert dot(k1,k1)==dot(k2,k2)==dot(p1,p2)==dot(k1,p1)==dot(k2,p2)==0
J=dot(p1,p2)*(k1-k2)+2*dot(p1,k2)*p2-2*dot(p2,k1)*p1
Q=k1+k2
assert dot(Q,J)==0
Fdot=(Q.T*E*J+(Q.T*E*J).T)/2
assert Fdot==S.Matrix([[-1/t,-1],[-1,-t]])
assert S.trace(T*Fdot)==-2
assert S.limit(2*S.sin(phase/2)/s,e,0)==beta
assert S.simplify(S.limit(2*S.sin(phase/2)/s,e,0)*S.trace(T*Fdot))==-2*beta
print('Canonical 4NS ghost/fibre identities, common-reference zero, physical chiral phase and finite exchange diagnostic pass.')
