import sympy as s
a,x,w=s.symbols('a x w',positive=True)
f=[2*w/(w+2*a),(w+2*a)/(2*a-w),(w-2*a)/(2*w)]
for i,j in [(0,1),(1,0),(2,2)]:assert s.cancel(1-f[i].subs(w,-w)-f[j])==0
R=(4*a*a+1)/(a*(4*a*a-1));d=1/(a*(4*a*a-1));x0=16*a*a/(4*a*a+1)**2
bshift=s.cancel(d*(1-2*x)/(1-2*x0));rad=[R*x,R*x*(1-x),R*(1-x),R]
b=[R/2+bshift,R*(2*x-1)/2-bshift,-R/2+bshift,-R/2-bshift]
g=[z+ra*w/(1+bb*w) for z,ra,bb in zip([0,x,1],rad,b)]+[-(1+b[3]*w)/(R*w)]
for i,j in [(0,2),(1,1),(2,0),(3,3)]:
 assert s.cancel(1-g[i].subs(w,-w)-g[j].subs(x,1-x))==0
# Node-fixed reflected parent: H(z)=(1-x) z/(z-x), relabel order [0,∞,1,x]
H=lambda z:(1-x)*z/(z-x)
for i,j in [(0,0),(1,3),(2,2),(3,1)]:
 assert s.cancel(H(g[i].subs(w,-w))-g[j].subs(x,1-x))==0
# reflection of cubic orbit, compact PCO pair and cyclic averages
pco=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
assert set(1-p for p in pco)==set(pco)
def orbit(x):
 out=[]
 for k in range(4):
  y=1-x if k%2 else x;ps=[s.Integer(-1),s.Integer(2)]
  for j in range(k):ps=[s.cancel(1-y/z) for z in ps];y=1-y
  out.append(tuple(ps))
 return out
def equal(p,q):return any(all(s.cancel(a-b)==0 for a,b in zip(p,z)) for z in [q,q[::-1]])
for p in orbit(x):
 assert any(equal(tuple(s.cancel(H(z)) for z in p),q) for q in orbit(1-x))
# reverse CP traces both orientations
from itertools import permutations
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[j,:]
def words(D,Y):
 st={'Y':Y,'G':E(0,0),'W':E(0,2),'B':E(2,0)};ans=set()
 for p in permutations(st):
  M=D
  for k in p:M=M*st[k]
  if s.trace(M):ans.add(p);assert s.trace(M)==1
 return ans
orig=words(E(0,1),E(1,0));opp=words(E(1,0),E(0,1))
rev=lambda word:tuple({'W':'B','B':'W'}.get(k,k) for k in word[::-1])
assert {rev(w) for w in orig}==opp
print('cubic and quartic reflected germs, node-fixed PCO orbit and CP reversal exact PASS') 
# Actual two-cubic tails q' preserved under node-fixed reflection.
q=s.symbols('q',positive=True)
f1=s.Matrix([[2,0],[1,2*a]]);f2=s.Matrix([[1,2*a],[-1,2*a]]);f3=s.Matrix([[1,-2*a],[2,0]])
G=f2*s.Matrix([[0,-q],[1,0]])*f2.adjugate()
T0=s.Matrix([[1,-s.cancel(G[0,0]/G[1,0])],[1,0]])
maps=[T0*G*f3,T0*G*f1,T0*f3,T0*f1]
xx=s.cancel(maps[1][0,1]/maps[1][1,1])
C=s.Matrix([[1,-xx],[1,0]])
mr=[C*m for m in maps];mr=mr[1:]+mr[:1]
act=lambda M,z:s.cancel((M[0,0]*z+M[0,1])/(M[1,0]*z+M[1,1]))
Hmat=s.Matrix([[1-xx,0],[1,-xx]])
flip=s.diag(-1,1)
for i,j in [(0,0),(1,3),(2,2),(3,1)]:
 assert s.cancel(act(Hmat*maps[i]*flip,w)-act(mr[j],w))==0
left=[(act(T0,p),act(T0*G,r)) for p in pco for r in pco]
right=[tuple(act(C,z) for z in v) for v in left]
for pair in left:
 assert any(equal(tuple(act(Hmat,z) for z in pair),z) for z in right)
# All rational vertical stages have exact homogeneous degree, so reflection
# of coordinates (ambient negative scale) is algebraic, no fractional branch.
from math import comb
for charges,nb,eta,n_der in [
 ([0,-2,-1,-1,-2,2,2],2,3,5),
 ([-2,-1,-1,2],1,2,3),
 ([-1,-1],0,1,1),
]:
 assert sum(charges)==-2
 nphi=sum(z*z for z in charges)
 phi=(nphi-4)//2
 n_c=nb+3
 dg=comb(n_c,2)+comb(nb,2)-n_c*nb-eta
 assert phi+dg-1-n_der==-1
 assert phi+dg-1-(n_der-1)==0
# Odd coefficients in fixed order ζYs ζYg: both original words +, reversed −,
# and their corresponding bare cubes have same relative minus.
def sign(word):
 odd={'D':1,'Y':0,'G':0,'W':1,'B':1}
 ans=(-1)**sum(sum(odd[k] for k in word[:word.index(mark)]) for mark in ['Y','G'])
 return ans*(-1 if word.index('G')<word.index('Y') else 1)
assert sign(('D','Y','G','W','B'))==sign(('D','Y','W','B','G'))==1
assert sign(('D','W','B','G','Y'))==sign(('D','G','W','B','Y'))==-1
assert sign(('D','Y','G'))==1 and sign(('D','G','Y'))==-1
print('exact reflected two-cubic tails, homogeneity and coefficient parity PASS')
