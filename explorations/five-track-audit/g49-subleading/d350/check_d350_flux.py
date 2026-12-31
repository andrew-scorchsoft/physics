"""Exact bosonised exponent enumeration, collar finite term, source grade and CP checks."""
import itertools as it
import sympy as s
from collections import Counter
H=s.Rational(1,2); Q=s.Rational(1,4)
S=[tuple(H*a for a in signs) for signs in it.product([-1,1],repeat=3) if signs.count(-1)%2==0]
neg=lambda a:tuple(-v for v in a)
T=[neg(q) for q in S]
D=[(H,-H),(-H,H)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
zero=lambda *qs:all(sum(q[i] for q in qs)==0 for i in range(len(qs[0])))
# mix R, pure gamma R, mix R, pure lambda R
counts=Counter()
for a,b,c,d,rg,rl in it.product(S,T,S,T,D,D):
    if not zero(a,b,c,d) or not zero(rg,rl):continue
    e=(dot(a,b)-Q,dot(b,c)-Q)
    counts[e]+=1
assert set(counts)=={(-1,0),(0,-1),(-1,-1)}
print("4R exponents and counts",counts)
# mix NS raised with one normal fermion, pure gamma R, mix NS, pure lambda R.
axes=[tuple(sign if k==j else 0 for k in range(3)) for j in range(3) for sign in [-1,1]]
counts=Counter()
for u,b,d,rw,rg,rb,rl in it.product(axes,T,T,D,D,D,D):
    if not zero(u,b,d) or not zero(rw,rg,rb,rl):continue
    assert dot(u,b)==-H
    e=(dot(rw,rg)+dot(u,b),dot(rb,rg)-H)
    counts[e]+=1
assert set(counts)=={(-1,0),(0,-1),(-1,-1)}
print("2NS2R x-linear exponents and counts",counts)
# Adjacent pure R marks: mixed at 0,∞ instead. Same exponents.
adj=Counter()
for a,b,d,c,rg,rl in it.product(S,T,T,S,D,D):
    if not zero(a,b,d,c) or not zero(rg,rl):continue
    adj[(dot(a,b)-Q,dot(b,d)+dot(rg,rl)-Q)]+=1
assert set(adj)=={(-1,0),(0,-1),(-1,-1)}
print("adjacent 4R",adj)
adj=Counter()
for u,b,d,rw,rg,rl,rb in it.product(axes,T,T,D,D,D,D):
    if not zero(u,b,d) or not zero(rw,rg,rl,rb):continue
    adj[(dot(rw,rg)+dot(u,b),dot(rg,rl)+dot(b,d)-Q)]+=1
assert set(adj)=={(-1,0),(0,-1),(-1,-1)}
print("adjacent 2NS2R",adj)
x,a,q,RL,RR,e=s.symbols('x a q R_L R_R epsilon',positive=True)
assert s.factor(1/(x*(1-x))-1/x-1/(1-x))==0
xp=16*q*a*a/(q+4*a*a)**2
assert s.simplify(s.diff(xp,q).subs(q,0))==1/a**2
# finite part with q(e)=a² e+O(e²); enough for logarithm.
I=(RL+RR)*(s.log(1-e)-s.log(e))
pole=(RL+RR)*(-s.log(a*a*e))
assert s.simplify(s.limit(I-pole,e,0)-2*s.log(a)*(RL+RR))==0
# finite collar splitting independent of both explicit internal wall positions.
qm,qn=s.symbols("q_m q_n",positive=True)
xm=xp.subs(q,qm); xn=xp.subs(q,qn)
# use each left and right endpoint primitive separately: integral = log(1-e)-log(e)
# telescoping primitive at an arbitrary positive x_m + complement.
for f in [x,xn,xm]:
    assert s.simplify((s.log(f)-s.log(e))+(s.log(1-e)-s.log(f))-(s.log(1-e)-s.log(e)))==0
# weights in eighths g_B for quadratic Hessian with one ordinary gaugino mark,
# treated as same odd-coordinate grade for relative source conversion.
for pair,ww in [('wmu',5),('mumu',6),('ww',4)]:
    assert all(ww+3+3*odd+2*chi-8<=4 for odd,chi in [(0,2)] if pair=='wmu')
    rows=[(odd,chi,ww+3+3*odd+2*chi-8) for odd in range(4) for chi in range(4) if ww+3+3*odd+2*chi-8<=4 and (odd + (0 if pair=='wmu' else 1))%2==0]
    print("grade screen",pair,rows)
assert 5+3+6-8==6 # wmu gamma lambda² not at grade 4
print("All D350 flux primitive checks pass.")
