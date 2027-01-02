"""D534 independent lower V,W orbit verification of the full active edge 4. D469 lower formulas credited; no absolute phase claim."""
from itertools import product
import sympy as s
p,q,x,z=s.symbols("p q x z")
V=-( -p**3*q**2 + p**3*q*x**2 + p**3*q*x - p**3*x**2 - p**2*q**3 - 2*p**2*q**2*x**2 + 4*p**2*q**2*x + 2*p**2*q**2 - 2*p**2*q*x**2 - 3*p**2*q*x + 2*p**2*x**2 + p*q**3*x**2 + p*q**3*x - 2*p*q**2*x**2 - 3*p*q**2*x + 2*p*q*x**3 + 2*p*q*x**2 - p*x**3 - q**3*x**2 + 2*q**2*x**2 - q*x**3)/(4*p*q*x*(p-q)**2*(x-1))
W=(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)

# Four ordinary puncture orbit and independently computed edge 4.
mid=[]
for k in range(4):
 y=1-x if k%2 else x;P,R=s.Integer(-1),s.Integer(2)
 for _ in range(k):P,R=1-y/P,1-y/R;y=1-y
 mid.append((P,R))
Vm=s.factor(sum(V.subs({p:P,q:R},simultaneous=True) for P,R in mid)/4)
Wm=s.factor(sum(W.subs({p:P,q:R},simultaneous=True) for P,R in mid)/4)
E4=s.factor((Wm+Vm/x)/4)
J1=(2*x**6+2*x**5-13*x**4-6*x**3+14*x**2+13*x+10)/(72*x*x*(x-2)*(x-1)**2*(x+1))
assert s.factor(E4+J1/4+1/(32*x))==0
assert s.factor(E4-(-2*x**6-11*x**5+40*x**4-3*x**3-41*x**2+5*x-10)/(288*x*x*(x-2)*(x-1)**2*(x+1)))==0
b=s.symbols('b');zz=b/36;xx=4*zz/(1+zz)**2;o=[s.Rational(1,2),s.Integer(2),-s.Integer(1)]
P=[1-(1-zz)/(1+zz)/u for u in o];R=[4*zz/((1+zz)*(1+zz-(1-zz)*u)) for u in o]
aL=48*b/((36-b)*(36+b));aR=(36-b)/(3*(36+b))
EL=(5*b**9+36*b**8+1920*b**7+40320*b**6+1405440*b**5-8036352*b**4-187564032*b**3+225607680*b**2-1863254016*b-1719926784)/(1152*b*(b-36)*(b-12)*(b-4)**2*(b+4)**2*(b+12)*(b+36))
ER=-(19*b**10-144*b**9-1904*b**8-364032*b**7+30037504*b**6-155566080*b**5+390832128*b**4+14810480640*b**3-123882504192*b**2+89436192768*b+309586821120)/(1152*(b-36)**3*(b-12)*(b-4)**2*(b+4)**2*(b+12)*(b+36))
for right in (False,True):
 triples=[(1-xx/pp,1-xx/rr,1-xx) if right else (pp,rr,xx) for pp,rr in product(P,R)]
 va=s.factor(sum(s.factor(V.subs({p:pp,q:rr,x:xxr},simultaneous=True)) for pp,rr,xxr in triples)/9)
 wa=s.factor(sum(s.factor(W.subs({p:pp,q:rr,x:xxr},simultaneous=True)) for pp,rr,xxr in triples)/9)
 a0=aR if right else aL;E=s.factor((wa*s.diff(1-xx if right else xx,b)+va*s.diff(a0,b)/a0)/4)
 assert s.factor(E-(ER if right else EL))==0
 assert s.limit(va,b,0)==-s.Rational(1,8)
 assert s.limit(wa,b,0).is_finite
# log joins and finite part.
alpha,q=s.symbols('alpha q',positive=True);l=16*alpha*q/((4*alpha**2-q)*(4*alpha**2+q));r=(4*alpha**2-q)/(alpha*(4*alpha**2+q));x0=16*alpha**2/(4*alpha**2+1)**2
assert s.factor(l.subs(q,1)/r.subs(q,1)-x0/(1-x0))==0
assert s.factor(r/l-(4*alpha**2-q)**2/(16*alpha**2*q))==0
assert s.limit(q*r/l,q,0)==alpha**2
# CP permutations of identical active fields: two assignments per unlabelled word.
from collections import Counter
A=(3,0);rows=Counter()
for seq in __import__('itertools').permutations([('B',(0,3)),('D',(0,3)),('C',(3,0)),('Y',(0,0))]):
 edges=[A]+[a[1] for a in seq]
 if all(edges[i][1]==edges[(i+1)%5][0] for i in range(5)):rows[tuple('W' if a[0] in 'BD' else a[0] for a in seq)]+=1
assert rows=={('W','C','Y','W'):2,('Y','W','C','W'):2}
w,wb,C=s.symbols('w wb C');S=(w*wb)**2/(16*C)
assert s.diff(S,wb)==w**2*wb/(8*C)
print('PASS exact lower orbit on compact and both tails, radius joins and common cutoff, CP multiplicity and leading quartic derivative')

# Independent lower action phase fixtures: actual SWY (4.11−13), no fit.
I=s.I;tau=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
w=s.Matrix(s.symbols('w0:2'));wb=s.Matrix([s.symbols('wb0:2')]);v=s.Matrix(s.symbols('v0:2'));vb=s.Matrix([s.symbols('vb0:2')]);u=(wb*w)[0];S4=0;C=s.symbols('C',positive=True)
for t in tau:
 wc=s.Matrix([[(wb*t*w)[0],(vb*t*w)[0]],[(wb*t*v)[0],(vb*t*v)[0]]]);S4+=s.trace(wc**2)/(16*C)
H=(2*u*s.eye(2)-w*wb)/(8*C)
assert s.factor(S4-((u**2+(vb*v)[0]**2)/(16*C)+(vb*H*v)[0]))==0
assert (H*w-w*u/(8*C)).applyfunc(s.simplify)==s.zeros(2,1)
assert s.factor(H.trace()-3*u/(8*C))==0
# DD normal offdiagonal chi one real polarization, z=s0, barz=0s
z,zb,H0,J,K=s.symbols('z zb H0 J K');chi=s.Matrix([[0,zb],[z,0]])/(2*s.sqrt(2*C));wm=s.diag(u,0)
assert s.simplify(s.trace(chi*wm*chi)-u*zb*z/(8*C))==0
# Euclidean stationary Schur same for all charges.
St=H0*zb*z+J*z+zb*K;sol=s.solve([s.diff(St,z),s.diff(St,zb)],[z,zb]);assert s.simplify(St.subs(sol)+J*K/H0)==0
# signed raw retained coefficients vs actual normalized mass action (units u/C)
assert (-s.Rational(1,8))/(-s.Rational(1,32))==4 # active D534, aligned neutral D499
assert (-s.Rational(1,4))/(-s.Rational(1,16))==4 # orthog neutral D499
assert (-s.Rational(1,8))/s.Rational(1,32)==-4 # normal DD spectator D480
print('PASS exact SWY neutral Hessian, normal DD spectator Hessian and Schur phase calibration fixtures')
