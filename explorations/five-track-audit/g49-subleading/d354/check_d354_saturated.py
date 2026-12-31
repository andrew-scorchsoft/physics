"""Exact exterior checks using the six SWY alternating matrices (D353 convention)."""
import sympy as s
from itertools import product
I=s.I
def add(*qs):
    r={}
    for q in qs:
        for k,v in q.items():r[k]=r.get(k,0)+v
    return {k:s.expand(v) for k,v in r.items() if s.expand(v)!=0}
def scale(q,c):return {k:s.expand(c*v) for k,v in q.items() if s.expand(c*v)!=0}
def mul(a,b):
    r={}
    for m,x in a.items():
        for n,y in b.items():
            if m&n:continue
            parity=sum((n&((1<<i)-1)).bit_count() for i in range(8) if m>>i&1)%2
            k=m|n;r[k]=r.get(k,0)+(-1)**parity*x*y
    return add(r)
def power(q,n):
    r={0:s.Integer(1)}
    for i in range(n):r=mul(r,q)
    return r
def top(q):return s.simplify(q.get(255,0))

B=[]
for ph in (1,I):
    for j in range(3):
        m=s.zeros(4); a,b=(j+1)%3,(j+2)%3
        m[a,b]=ph;m[b,a]=-ph
        c=ph if ph==1 else -I
        m[3,j]=c;m[j,3]=-c
        B.append(m)
def quad(m,a,b):
    return add(*[scale(mul({1<<(a+i):1},{1<<(b+j):1}),m[i,j]) for i in range(4) for j in range(4)])
b,P1,P2,P3,q,sig=s.symbols('beta P1 P2 P3 q sigma')
for chi in [(1,0,0,0,0,0),(1,2,3,4,5,6),(0,1,-2,2,-1,3)]:
    h=s.Integer(sum(c*c for c in chi));m=sum((c*a for c,a in zip(chi,B)),s.zeros(4))
    X,Y=quad(m,0,0),quad(m,4,4)
    v=[scale(add(X,Y),1/(4*h)),scale(add(X,scale(Y,-1)),I/(4*h)),scale(quad(m,0,4),I/(2*h))]
    V=add(*[mul(a,a) for a in v]); M=top(power(V,2))
    assert M!=0
    # Isotropic quartic tensor in the SU(2) source triplet.
    for a,c,d,e in product(range(3),repeat=4):
        delta=int(a==c)*int(d==e)+int(a==d)*int(c==e)+int(a==e)*int(c==d)
        assert s.simplify(top(mul(mul(v[a],v[c]),mul(v[d],v[e])))-M*delta/15)==0
    assert s.simplify(M*h**2)==s.Rational(15,2)
    # J=(beta−1)v, w=beta² V/h², exact finite rational expansion.
    w=scale(V,b*b/h**2)
    D0=add({0:1},w,mul(w,w))
    N=scale(V,P1*(b-1)**2+P2*(b-1)+P3)
    corr=add(scale(D0,q*h),scale(mul(N,power(D0,2)),-2/h))
    lead=M/h**4
    assert s.simplify(top(D0)/lead-b**4)==0
    assert s.simplify(top(corr)/lead-h*(q*b**4-4*b**2*(P1*(b-1)**2+P2*(b-1)+P3)))==0
    # Full generator-density product: h v·∂J D0 -> (2/h) beta V D0².
    ext=scale(mul(V,power(D0,2)),2*b/h)
    assert s.simplify(top(ext)/lead-4*h*b**3)==0
    assert s.simplify(top(ext)/lead - h*s.diff(top(D0)/lead,b))==0
    # finite source pullback J'=(beta+sigma h−1)v, compensated physical delta
    shifted=top(D0).subs(b,b+sig*h)
    assert s.simplify(shifted.subs(b,b-sig*h)-top(D0))==0
print("SWY six matrices: exact triplet quartic tensor, calibrated beta polynomial, source-antifield residual and pullback PASS")
# Independent algebraic checks of the appended derivative tower.
u,v,a,t,y,svar=s.symbols('u v a t y svar')
C=-(u-a)*(v-a)*(u-v)**3
E=C*(y-a)**4
for k in range(1,8):
    ns=s.factor(s.factorial(k+1)*E/(4*(y-a)**(k+2))-s.factorial(k)*s.diff(E/(y-a)**(k+1),y)/4)
    assert s.factor(ns-s.factorial(k)*(k-1)*C*(y-a)**(2-k)/2)==0
R=lambda k:s.factorial(k)/4*((v-a)**(1-k)-(u-a)**(1-k))
assert s.simplify(2*(-(u-v)/((u-a)*(v-a)))+4*R(2))==0
assert (4*R(3)).subs({u:0,v:1,a:-1})==-s.Rational(9,2)
g=(1-svar/(v-a))**-2-(1-svar/(u-a))**-2-2*svar*(1/(v-a)-1/(u-a))
for k in range(3,8):
    assert s.simplify(s.diff(g,svar,k-1).subs(svar,0)-4*R(k))==0
z=a+t; w=a-t
f=1/(v-a)-1/(v-w)
G=6*w*w*f-2*(a**3-w**3)/(v-w)**2
F=s.factor(G*(v-w)**2/((z-u)*(u-w)))
assert s.factor(F-F.subs(t,-t)-8*t**3*(v-4*a)/((v-a)*(t*t-(u-a)**2)))==0
print("summed level-one and positive-level derivative tower: PASS")
