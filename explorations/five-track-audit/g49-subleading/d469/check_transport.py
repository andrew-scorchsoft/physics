import sympy as s
c,r,u,v,p,q,a,d,b,t,rx=s.symbols('c r u v p q a d b t rx')
def phi(lst):return s.prod((x-y)**(-qx*qy) for i,(x,qx) in enumerate(lst) for y,qy in lst[i+1:])
def vand(lst):return s.prod(x-y for i,x in enumerate(lst) for y in lst[i+1:])
def diff_eta(es,P,Q):
 # from fastWickDiff with 2 eta and 2 xi, first xi=rx,last=P
 h,j=es
 return (P-Q)*(1/((j-rx)*(h-P)*(h-Q))-1/((h-rx)*(j-P)*(j-Q)))
def sign(g):
 rank={'c':0,'b':1,'e':2,'x':3}
 return (-1)**sum(rank[g[j]]>rank[g[i]] for i in range(len(g)) for j in range(i))
# after removing b and c(Y) and taking residue sign +, V1 group
# external order cC cC' etaC xi'Y cW cV etaX bX xiP 
g1=['c','c','e','x','c','c','e','b','x']
print('sign1',sign(g1))
F=sign(g1)*phi([(r,-2),(u,-1),(v,-1),(d,2)])*vand([c,t,u,v])/s.prod(i-b for i in [c,t,u,v])*diff_eta((c,a),p,u)
W1=s.factor((2*s.diff(F,a,t,rx)+s.diff(F,d,t,rx)+s.diff(F,b,t,rx)).subs({a:q,d:q,b:q,t:c,rx:r})*(-s.Rational(1,4))/(u-v))
W1i=s.factor(s.limit(W1.subs({c:0,u:1}),v,s.oo));print('W1i',W1i)
# fused W, external order cC cC' etaC xi'Y etaW cV xiP
g2=['c','c','e','x','e','c','x'];print('sign2',sign(g2))
F2=sign(g2)*phi([(r,-2),(u,1),(v,-1)])*vand([c,t,v])*diff_eta((c,u),q,r)
W2=s.factor(s.diff(F2,t,rx).subs({t:c,rx:r})*(-s.Rational(1,4))/(u-v))
W2i=s.factor(s.limit(W2.subs({c:0,u:1}),v,s.oo));print('W2i',W2i)
print('total',s.factor(W1i+W2i))

assert s.factor(W1i+W2i-(p-r)**2*(q-r)**2*(p+q-2)/(4*p*q*r**2*(p-q)**2*(r-1)**2))==0
import sympy as s
a,q=s.symbols('a q', positive=True)
f2=s.Matrix([[1,2*a],[-1,2*a]])
G=f2*s.Matrix([[0,-q],[1,0]])*f2.adjugate()
z4=s.cancel(G[0,0]/G[1,0]);T=s.Matrix([[1,-z4],[1,0]])
f1=s.Matrix([[2,0],[1,2*a]])
m=T*G*f1;X=s.factor(m[0,1]/m[1,1])
def act(M,z):return s.cancel((M[0,0]*z+M[0,1])/(M[1,0]*z+M[1,1]))
W=lambda p,r,x:(p-x)**2*(r-x)**2*(p+r-2)/(4*p*r*x*x*(p-r)**2*(x-1)**2)
vals=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
print('x',X)
for side in ['L','R']:
 mean0=0;mean1=0
 for p in vals:
  for pp in vals:
   P,Q=act(T,p),act(T*G,pp);xx=X
   if side=='R':P,Q,xx=1-X/P,1-X/Q,1-X
   w=s.factor(W(P,Q,xx))
   z=s.series(w,q,0,1).removeO()
   mean0+=s.expand(z).coeff(q,-1)/9;mean1+=s.expand(z).coeff(q,0)/9
 assert s.factor(mean0)==0
 assert s.factor(mean1)==(s.Rational(-135,32) if side=='L' else s.Rational(7,32))
 print(side,'pole',s.factor(mean0),'constant',s.factor(mean1))

import sympy as s
p,q,x,A,B=s.symbols('p q x A B')
N= -p**3*q**2 + p**3*q*x**2 + p**3*q*x - p**3*x**2 - p**2*q**3 - 2*p**2*q**2*x**2 + 4*p**2*q**2*x + 2*p**2*q**2 - 2*p**2*q*x**2 - 3*p**2*q*x + 2*p**2*x**2 + p*q**3*x**2 + p*q**3*x - 2*p*q**2*x**2 - 3*p*q**2*x + 2*p*q*x**3 + 2*p*q*x**2 - p*x**3 - q**3*x**2 + 2*q**2*x**2 - q*x**3
Z=-N/(4*p*q*x*(p-q)**2*(x-1))

W=lambda p,q,x:(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
Vs=[];Ws=[]
for k in range(4):
 y=1-x if k%2 else x;ps=[s.Integer(-1),s.Integer(2)]
 for j in range(k):ps=[s.cancel(1-y/z) for z in ps];y=1-y
 Vs.append(s.cancel(Z.subs({p:ps[0],q:ps[1]},simultaneous=True)));Ws.append(s.cancel(W(*ps,x)))
V=s.factor(sum(Vs)/4);w=s.factor(sum(Ws)/4);J=s.factor(-(V+s.Rational(1,8))/x-w);
print('V',V,'W',w,'Jcentral',J,flush=True)
print('int central',s.integrate(J,x),flush=True)

assert s.factor(J-(2*x**6+2*x**5-13*x**4-6*x**3+14*x**2+13*x+10)/(72*x**2*(x-2)*(x-1)**2*(x+1)))==0
print("exact W, endpoint and central orbit checks pass")