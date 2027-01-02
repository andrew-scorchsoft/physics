#!/usr/bin/env python3
"""Exact reflected fixed-horizontal UHP finite part and actual Möbius cut diagnostics."""
import sympy as S
import mpmath as m
x,z,y=S.symbols('x z y')
a,p,A=S.symbols('a p A')
# Full generic D486 local PCO numerator, no spin branch ambiguity (combined integer powers).
H=(28*x*x*y*y*z-103*x*x*y*y-123*x*x*y*z+400*x*x*y+140*x*x*z-400*x*x
   -186*x*y*y*z+680*x*y*y+620*x*y*z-1880*x*y-400*x*z+800*x
   +320*y*y*z-1200*y*y-760*y*z+2400*y)
P=(y-5)*(y-4)*H
N=P/(10*y*y)
C0=-4*p*p*(p-2)/(a*a*(a-2)); E0=1/y**2; Ereg=-1/(p*p*(A-y)**2)
F0=C0*(a-x)**2*(a-2)*(a-z)*(a-y)**4
G4=-(((a-p)*S.diff(F0,a)-5*F0)*E0+(a-p)**2*((a-p)*S.diff(F0,a)-F0)*Ereg.subs(A,a)+2*(a-p)**3*F0*S.diff(Ereg,A).subs(A,a))/4
M4=-(a-y)**2*(p-y)**2/(y*y)*(4*((a-2)*(p-z)+(p-2)*(a-z))*(a-x)*(p-x)+(p-2)*(p-z)*(a-x)**2+(a-2)*(a-z)*(p-x)**2)
actual=S.factor((G4+G4.xreplace({a:p,p:a})-M4).subs({a:4,p:5}))
assert S.simplify(actual-N)==0

# With actual two-descended reflected tensor sign +, U=T(z,y)+T(y,z).
# Put over Pz*Py; the antisymmetric numerator is divisible by z-y exactly.
num=z*z*(x-z)*P-y*y*(x-y)*P.xreplace({z:y,y:z})
F0,rem=S.div(S.expand(num),z-y,z)
assert S.expand(rem)==0
F=F0/(10*(x-2))
basis=[(S.Integer(0),1,2),(S.Integer(0),2,2),(x,1,2),(x,2,2),(S.Integer(2),1,1)]
def extract(F,w,a,m,d):
    q=S.prod((w-b)**e for b,e in [(0,2),(x,2),(2,1)] if b!=a)
    Qa=q.subs(w,a);Fa=F.subs(w,a)
    if m==d:return S.factor(Fa/Qa)
    return S.factor(S.diff(F,w).subs(w,a)/Qa-Fa*S.diff(q,w).subs(w,a)/Qa**2)
rows=[extract(F,z,*b) for b in basis]
C=S.Matrix([[extract(Fy,y,*b) for b in basis] for Fy in rows])
assert all(S.simplify(C[i,j]-C[j,i])==0 for i in range(5) for j in range(5))
Pz=z*z*(z-x)**2*(z-2);Py=y*y*(y-x)**2*(y-2)
# polynomial reconstruction rather than slow double rational cancellation
reconstructed=sum(C[i,j]*S.cancel(Pz/(z-basis[i][0])**basis[i][1])*S.cancel(Py/(y-basis[j][0])**basis[j][1]) for i in range(5) for j in range(5))
assert S.cancel(reconstructed-F)==0
print('Generic PCO numerator, preserved mirror and tensor decomposition PASS')

ix={(p,m):i for i,(p,m,_) in enumerate(basis)}
def c(a,m,b,n):return C[ix[a,m],ix[b,n]] if (a,m) in ix and (b,n) in ix else S.Integer(0)
pun=[S.Integer(0),x,S.Integer(2)]
assert S.simplify(sum(c(a,1,b,1) for a in pun for b in pun))==0
L=[];R=0
for a,b in [(pun[0],pun[1]),(pun[0],pun[2]),(pun[1],pun[2])]:
    L.append(S.factor(-2*c(a,1,b,1)))
    R+=(c(a,1,b,2)-c(a,2,b,1))/(a-b)
R=S.factor(R)
expectedR=-(47*x**7-1185*x**6+6818*x**5-9200*x**4-36080*x**3+137600*x**2-160000*x+64000)/(10*x**3*(x-2)**5)
expectedL=[8*(29*x**3-350*x**2+1250*x-1200)/(x**3*(x-2)**2),88*(x**2-10*x+10)/(x**2*(x-2)**2),-4*(95*x**5-1511*x**4+8474*x**3-20680*x**2+22000*x-8800)/(5*x**2*(x-2)**5)]
assert S.simplify(R-expectedR)==0
assert all(S.simplify(a-b)==0 for a,b in zip(L,expectedL))
print('Independent exact generic circular finite-part coefficients PASS')
diag=[S.factor(c(a,1,a,1)) for a in pun]
mixed=[S.factor(c(a,2,a,1)) for a in pun]
power=[S.factor(c(a,2,a,2)/2) for a in pun]
assert diag[0]==80*(2*x-15)/x**3 or S.simplify(diag[0]-80*(2*x-15)/x**3)==0
assert mixed[0]==-200/x**2
assert power[0]==power[2]==0

# All regular angular means removed by round holes; convergent correction.
C1=C.subs(x,1);b1=[(int(a.subs(x,1)),n) for a,n,d in basis]
rcoeff=[]
for k in range(16):
    A_k=0
    for a in [0,1,2]:
        v=S.Matrix([0 if a==b else (-1)**k*S.binomial(n+k-1,k)/S.Integer(a-b)**(n+k) for b,n in b1])
        A_k-=(v.T*C1*v)[0]/(2*(k+1))
    rcoeff.append(S.factor(A_k))
assert rcoeff[:3]==[S.Rational(5861,5),S.Rational(2621,20),-S.Rational(32411,80)]
print('Exact regular round-hole correction coefficients',rcoeff[:5])

# Explicit geometric B.1 Möbius germs and contact shifts.
alpha,w=S.symbols('alpha w',positive=True)
M=lambda t:2*x*t/(2-x+x*t)
fs=[2*w/(2*alpha+w),(2*alpha+w)/(2*alpha-w),(w-2*alpha)/(2*w)]
lam=[];mub=[]
for f,a in zip(fs,pun):
    g=S.cancel(M(f)-a)
    r=S.factor(S.limit(g/w,w,0))
    b=S.factor(S.limit((g-r*w)/w**2,w,0))
    lam.append(r);mub.append(S.factor(b/r**2))
assert all(S.simplify(a-b)==0 for a,b in zip(lam,[2*x/(alpha*(2-x)),x*(2-x)/(2*alpha),2*(2-x)/(alpha*x)]))
assert all(S.simplify(a-b)==0 for a,b in zip(mub,[-(x+2)/(4*x),(1-x)/(x*(2-x)),(4-x)/(4*(2-x))]))
shape=-sum(c*b for c,b in zip(mixed,mub))
assert shape.subs(x,1)==-150
ls=-sum(c*S.log(l/(2*alpha)) for c,l in zip(diag,lam))
assert S.simplify(ls.subs({x:1,alpha:3})+(S.Rational(5824,5)*S.log(9)+S.Rational(6264,5)*S.log(36)))==0
fp=R+L[0]*S.log(x)+L[1]*S.log(2)+L[2]*S.log(2-x)
assert S.simplify(fp.subs(x,1)-(200+88*S.log(2)))==0
print('B.1 mapped local cut scales and finite shape shifts PASS')

m.mp.dps=50
lo=m.mpf(73)/71; hi=m.mpf(37)/35
for label,expr in [('circular',fp),('shape',shape),('circular+shape',fp+shape),('log shift',ls.subs(alpha,3)),('all fixed geometric shifts',(fp+shape+ls).subs(alpha,3))]:
    val=m.quad(S.lambdify(x,expr,'mpmath'),[lo,hi])
    print(label,val)
# Numeric round-hole diagnostic data were independently integrated in actual round
# disks, not angular-first strip deletions. Compare to exact regular-mean series.
for d,rawfp in [('0.2','308.0659300640093'),('0.1','272.73164262085993'),('0.05','263.92826579193934'),('0.025','261.72962923551677')]:
    dd=m.mpf(d)
    corr=sum(m.mpf(int(v.p))/int(v.q)*dd**(2*k+2) for k,v in enumerate(rcoeff))
    residual=m.mpf(rawfp)-(200+88*m.log(2)+corr)
    assert abs(residual)<m.mpf('2e-6')
print('Independent direct round-hole diagnostic agrees with exact correction series (not a precision physical integral).')
print('All fixed horizontal geometry checks PASS; no physical sewn source or half-order coefficient.')
