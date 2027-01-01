import sympy as s
from itertools import combinations
u,b,fL,fT,r,j,JL,JT=s.symbols('u b fL fT r j JL JT', nonzero=True)
S=(r*u)**2/2-b*b/2-fL*r*u-fT*b+JL*fL+JT*fT+j*u
sol=s.solve([s.diff(S,x) for x in (u,b,fL,fT)],(u,b,fL,fT))
assert all(s.simplify(sol[x]-v)==0 for x,v in [(u,JL/r),(b,JT),(fL,JL+j/r),(fT,-JT)])
src=s.expand(S.subs(sol))
assert s.simplify(src-(JL**2/2-JT**2/2+j*JL/r))==0
L=s.symbols('L');srcL=s.expand(src.subs(JL,L/r))
assert s.simplify(srcL-((L+j/2)**2/r**2-(j/2)**2/r**2-(L**2/r**2+JT**2)/2))==0
assert s.simplify(srcL.subs({L:0,JT:0}))==0
assert s.simplify(s.diff(src,j)-JL/r)==0
# Check regular term in the current square (MZ D.18 typo diagnostic).
assert s.simplify(src.subs({j:0,JL:0}))==-JT**2/2
A,B,C=s.symbols('A B C',nonzero=True)
for eta,plus,minus in [(s.eye(2),s.Matrix([1,s.I]),s.Matrix([1,-s.I])),(s.diag(-1,1),s.Matrix([1,1]),s.Matrix([1,-1]))]:
 dot=lambda x,y:s.expand((x.T*eta*y)[0]);p=A*plus;k=B*minus;Q=p+k
 assert dot(p,p)==dot(k,k)==0
 lp=k/dot(p,k);lk=p/dot(p,k)
 for q,l in [(p,lp),(k,lk)]:
  u0=C/2;qlo=eta*q;llo=eta*l;W=s.simplify(u0*(llo*qlo.T-qlo*llo.T))
  assert s.simplify(q.T*W-u0*qlo.T)==s.zeros(1,2)
  assert not (W.has(A) or W.has(B))
  assert s.simplify(2*s.I*qlo*u0-s.I*C*qlo)==s.zeros(2,1)
 K=2*Q*Q.T*eta/dot(Q,Q)-s.eye(2)
 assert s.simplify(K*K-s.eye(2))==s.zeros(2)
 assert s.simplify(K*k-p)==s.zeros(2,1)
 assert s.simplify(K*p-k)==s.zeros(2,1)
 mixed=s.expand((s.Matrix([Q[0],0]).T*eta*(K*k))[0])
 assert s.simplify(mixed-eta[0,0]*A*(A+B))==0
 assert mixed.subs(A,0)==0
 assert mixed.subs(B,0).subs(A,0)==0
for M in (set(),set(range(4))):
 for degree in (2,8):
  for idx in combinations(range(10),degree): assert len(set(idx)^M) not in (0,10)
# Scalar gauge-invariant source combination.
a,b,c=s.symbols('a b c');assert s.linsolve([a+b,a+c,b-c],a,b,c)==s.FiniteSet((-c,c,c))
x,y=s.symbols('x y',nonzero=True);g=s.diag(1/y**2,1/y**2);coords=(x,y)
G=[[[s.simplify(sum(g.inv()[a,j]*(s.diff(g[j,c],coords[b])+s.diff(g[j,b],coords[c])-s.diff(g[b,c],coords[j]))/2 for j in range(2))) for c in range(2)] for b in range(2)] for a in range(2)]
Aframe=s.Matrix([y,0]);Dframe=s.Matrix([0,y])
def nabla(V,W):
 return s.Matrix([s.simplify(sum(V[b]*s.diff(W[a],coords[b]) for b in range(2))+sum(G[a][b][c]*V[b]*W[c] for b in range(2) for c in range(2))) for a in range(2)])
assert nabla(Aframe,Aframe)==Dframe and nabla(Aframe,Dframe)==-Aframe
assert nabla(Dframe,Aframe)==nabla(Dframe,Dframe)==s.zeros(2,1)
U=Aframe+s.I*Dframe;V=Aframe-s.I*Dframe
assert nabla(U,V)==s.I*V
assert sum([-sig*s.I/2 for sig in (1,1,-1,-1)])==0
alpha,y=s.symbols('alpha y',positive=True)
gc=4*s.pi**s.Rational(5,2)*alpha**2/y;CD=4*s.pi**3*y;kap=8*s.pi**s.Rational(7,2)*alpha**2/y
assert s.simplify(s.I*s.sqrt(2)*gc*CD/s.pi/(s.sqrt(2)*kap)-2*s.pi*s.I*y)==0
print('RR source inverse, bounded lift, charge normalisation and separated lower source: PASS')
