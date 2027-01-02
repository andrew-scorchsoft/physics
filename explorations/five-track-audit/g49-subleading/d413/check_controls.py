import mpmath as mp
import sympy as s
import itertools
mp.mp.dps=60
for t in [mp.mpf('0.001'),mp.mpf('.02'),mp.mpf('.11'),mp.mpf('-.15')]:
 a=mp.sin(mp.pi*t)/(mp.pi*t)*mp.gamma(1-2*t)*mp.gamma(1+t)/mp.gamma(1-t)
 b=mp.gamma(1-2*t)/mp.gamma(1-t)**2
 assert abs(a-b)<mp.mpf('1e-55')
 c=mp.exp(mp.fsum((2**j-2)*mp.zeta(j)*t**j/j for j in range(2,160)))
 assert abs(b-c)<mp.mpf('1e-55')
print('PASS gamma reflection and all-order convergent series')
E=s.eye(10);e=[E[:,i] for i in range(10)];g=s.diag(-1,*([1]*9));D=s.diag(1,1,1,1,*([-1]*6));I=s.I
dot=lambda a,b:(a.T*g*b)[0]
p1=e[0]+e[1];p2=e[0]-e[1]
q1=e[4]+I*e[5];q2=2*(e[4]-I*e[5]);k1=p1+q1;k2=p2+q2;k3=-p1-p2+2*e[6]
ks={1:k1,2:k2,3:k3,-1:D*k1,-2:D*k2,-3:D*k3}
for order, expected in [([-1,-2,-3,2,3,1],1),([-1,-2,2,-3,3,1],2)]:
 blocks={n:[dot(sum((ks[order[(j+i)%6]] for i in range(n)),s.zeros(10,1)),sum((ks[order[(j+i)%6]] for i in range(n)),s.zeros(10,1))) for j in range(6)] for n in [2,3]}
 assert blocks[2].count(0)==expected and 0 not in blocks[3]
 print('planar channels',order,blocks)
u1=e[2]+I*e[3];u2=e[2]-I*e[3]
F=lambda k,u:k*u.T*g-u*k.T*g
tr=lambda *args:s.trace(__import__('functools').reduce(lambda a,b:a*b,args))
def t8(A,B,C,D):
 return s.simplify(8*(tr(A,B,C,D)+tr(A,C,B,D)+tr(A,C,D,B))-2*(tr(A,B)*tr(C,D)+tr(A,C)*tr(B,D)+tr(A,D)*tr(B,C)))
for j in [1,2,3,4,5,7,8,9]:
 z=t8(F(2*p1,u1),F(2*p2,u2),F(D*k3,D*e[j]),F(k3,e[j]))
 assert z==512, (j,z)
print('PASS nonzero central dilaton t8 numerator')
a,b=s.symbols('a b')
P1=p1+a*p2;P2=p2+b*p1;Q1=q1+a*(e[4]-I*e[5]);Q2=q2+b/2*(e[4]+I*e[5]);K3=-P1-P2+2*s.sqrt((1+a)*(1+b))*e[6]
assert s.simplify(dot(P1+Q1,P1+Q1))==0 and s.simplify(dot(P2+Q2,P2+Q2))==0 and s.simplify(dot(K3,K3))==0
assert s.simplify(dot(P1,P1)+4*a)==0 and s.simplify(dot(P2,P2)+4*b)==0
print('PASS independent null cut family')
# Angular average and proper-time normalization of TT scalar bubble
x=s.symbols('x')
assert s.integrate(x*x*(1-x)**2/2,(x,0,1))==s.Rational(1,60)
print('PASS Schwinger P^4 Taylor coefficient')
# Nonlinear M5 physical scalar bubble: check H self-duality and TT tensor.
g6=s.diag(-1,1,1,1,1,1); E6=s.eye(6); v=[E6[:,i] for i in range(6)]
p=v[0]+v[1];q=v[0]-v[1];u=v[2]+s.I*v[3];w=v[2]-s.I*v[3]
def hform(a,b,c):
 return {(i,j,k):s.det(s.Matrix([[z[t] for z in [g6*a,g6*b,g6*c]] for t in [i,j,k]])) for i,j,k in itertools.permutations(range(6),3)}
H1=hform(p,u,v[4]-s.I*v[5]);H2=hform(q,u,v[4]+s.I*v[5])
for H in [H1,H2]:
 for ijk in itertools.combinations(range(6),3):
  other=tuple(i for i in range(6) if i not in ijk)
  parity=(-1)**sum(i>j for i in ijk for j in other)
  assert s.simplify(parity*s.prod(g6[i,i] for i in other)*H[other]-H[ijk])==0
def comp(H,m,a,b): return H.get((m,a,b),0)
K=s.Matrix(6,6,lambda m,n: s.simplify(sum((comp(H1,m,i,j)*comp(H2,n,i,j)+comp(H2,m,i,j)*comp(H1,n,i,j))*g6[i,i]*g6[j,j]/2 for i in range(6) for j in range(6))))
assert K==-8*(g6*u)*(g6*u).T
assert (w.T*K*w)[0]==-32
beta=s.symbols('B',positive=True)
xx=s.symbols('X')
# Δ/s = ((1-β²)/4 - x(1-x))
assert s.simplify(s.integrate(((1-beta**2)/4-xx*(1-xx))**2,(xx,(1-beta)/2,(1+beta)/2))-beta**5/30)==0
print('PASS M5 self-duality, tensor contraction, threshold integral')
# Local horizontal broken-current charge enumeration (SWY bosonization).
from collections import Counter
spins=[a+b for a in [(1,1),(-1,-1)] for b in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]]
exp=lambda a,b:(sum(i*j for i,j in zip(a,b))-1)//4
assert Counter(exp(a,b) for a,b in itertools.combinations(spins,2))=={-1:12,0:16}
for N in [2,4,8]:
 raw=[s.Rational(N,2)+sum(exp(a,b) for a,b in itertools.combinations(sub,2)) for sub in itertools.combinations(spins,N)]
 print('raw endpoint degree N=',N,'min=',min(raw))
 assert min(raw)=={2:0,4:-2,8:-8}[N]
print('PASS raw charge powers; cancellation requires summed Ward identity')
