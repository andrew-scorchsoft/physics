"""D508 independent lower transformed rational orbit, Gaussian bounds and finite-p BRST."""
import sympy as s
from itertools import product
p,q,x,z,t=s.symbols('p q x z t')
N=-p**3*q**2+p**3*q*x*x+p**3*q*x-p**3*x*x-p*p*q**3-2*p*p*q*q*x*x+4*p*p*q*q*x+2*p*p*q*q-2*p*p*q*x*x-3*p*p*q*x+2*p*p*x*x+p*q**3*x*x+p*q**3*x-2*p*q*q*x*x-3*p*q*q*x+2*p*q*x**3+2*p*q*x*x-p*x**3-q**3*x*x+2*q*q*x*x-q*x**3
V=-N/(4*p*q*x*(p-q)**2*(x-1))
W=(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
sub={p:p/(p-x),q:q/(q-x),x:1/(1-x)}
v=s.factor(V.subs(sub,simultaneous=True))
w=s.factor(W.subs(sub,simultaneous=True)/(1-x)**2)
cyc=[]
for k in range(4):
    y=1-x if k%2 else x
    pp=[s.Integer(-1),s.Integer(2)]
    for j in range(k):
        pp=[1-y/a for a in pp];y=1-y
    cyc.append(pp)
w_mid=s.factor(sum(s.factor(w.subs({p:a,q:b},simultaneous=True)) for a,b in cyc)/4)
Nc=9*x**6-27*x**5+9*x**4+27*x**3+3*x**2-21*x-22
Jc=Nc/(72*x**2*(x-2)*(x-1)**2*(x+1))
assert s.factor(w_mid-Jc)==0
o=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
xx=4*z/(1+z)**2
P=[1-(1-z)/(1+z)/i for i in o]
R=[4*z/((1+z)*(1+z-(1-z)*i)) for i in o]
forms=[]
for right in [False,True]:
    triples=[(1-xx/a,1-xx/b,1-xx) if right else (a,b,xx) for a,b in product(P,R)]
    va=s.factor(sum(s.factor(v.subs({p:a,q:b,x:c},simultaneous=True)) for a,b,c in triples)/9)
    wa=s.factor(sum(s.factor(w.subs({p:a,q:b,x:c},simultaneous=True)) for a,b,c in triples)/9)
    assert s.limit(va,z,0)==-s.Rational(1,8)
    assert s.limit(wa,z,0)==s.Rational(7,32)
    f=s.factor(va*2/(1-z*z)+wa*s.diff(1-xx if right else xx,z))
    assert s.limit(f,z,0).is_finite
    forms.append(f)
Nt=1121931*z**10+236196*z**9-204849*z**8+224532*z**7+953946*z**6+183996*z**5+26298*z**4-11844*z**3-2933*z**2-48*z+7
Jt=Nt/(4*(z-1)*(z+1)**3*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
assert s.factor(forms[0]-forms[1]-Jt)==0
# Positive measure, all α>=3, use substitution mapping positive t to each interval.
nc=s.Poly(s.cancel((1+t)**6*Nc.subs(x,t/(1+t))),t).all_coeffs()
nt=s.Poly(s.cancel((1+t)**10*Nt.subs(z,t/(36*(1+t)))),t).all_coeffs()
assert all(a<0 for a in nc)
assert all(a>0 for a in nt)
# Single momentum factor on both tails; actual D3 germ radius divided by 4 times gap.
alpha=s.symbols('alpha',positive=True)
aL=4*z/(alpha*(1-z*z));aR=(1-z)/(alpha*(1+z))
assert s.factor(aL/(4*xx)-(1+z)/(4*alpha*(1-z)))==0
assert s.factor(aR/(4*(1-xx))-(1+z)/(4*alpha*(1-z)))==0
# Canonical pure NS level-h BRST matrix, literal c partial-c ordering.
k=s.Matrix(s.symbols('k1:5',real=True));h=2*(k.T*k)[0]
Q=s.zeros(12);b0=s.zeros(12);Y,B,C,D=0,1,6,11
Q[B,Y]=-h;Q[C,B]=s.Rational(-1,2);Q[D,C]=-h
for i,j,ki in zip(range(2,6),range(7,11),k):
    Q[i,Y]=ki;Q[j,i]=-h;Q[C,i]=-ki;Q[j,B]=-ki;Q[D,j]=ki;b0[i,j]=-1
b0[Y,B]=-1;b0[C,D]=-1
assert s.simplify(Q*Q)==s.zeros(12)
assert s.simplify(Q*b0+b0*Q-h*s.eye(12))==s.zeros(12)
print("PASS exact transformed compact/tails = D488 J3c,J3t; positivity, equal momentum factors and finite-p NS BRST")
# Numerical diagnostics only of exact positive measures; no fitted five-cell normalization.
import mpmath as m
m.mp.dps=50
jc=s.lambdify(x,Jc,'mpmath');jt=s.lambdify(z,Jt,'mpmath')
for a in (3,5,8):
    z0=m.mpf(1)/(4*a*a);x0=4*z0/(1+z0)**2
    cc=m.quad(jc,[x0,.5,1-x0])
    L=lambda z:m.log(4*a*(1-z)/(1+z))
    P3=(cc+m.quad(jt,[0,z0]))/4
    direct=m.pi**2/4*(cc/L(z0)**2+m.quad(lambda z:jt(z)/L(z)**2,[0,z0]))
    probe=m.pi**2/4*(cc/(L(z0)+L(0))**2+m.quad(lambda z:jt(z)/(L(z)+L(0))**2,[0,z0]))
    print(a,"|Gamma(0)|, unsmeared, smeared, 4*smeared",*[m.nstr(p,35) for p in (P3,direct,probe,4*probe)])

