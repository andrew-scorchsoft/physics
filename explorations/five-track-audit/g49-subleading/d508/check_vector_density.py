import sympy as s
from sympy.polys.fields import field
from sympy import QQ
t,a,p,A,d,B,r=s.symbols('t a p A d B r')
# Base b removals in original D3, Wbar, Y0, W order; common sign stripped.
Cx=-1/(B*B*(B-1));Cd=t*(t-1)/(B*(t-B)*(B-1));E=1/(A-1)**2;P=d*d*(d-t)**2*(d-1)**4/(d-p)**2;K=-1/(t*(t-1)**2)
# Full odd permutation to bc,eta-xi,phi and G-first matter order (X+2 then Xm).
base=['c0','c0p','E0','psi','ct','Et','St','c1','xi','cR','ER','SR','eta','b','Ep','G','base']
for target,expected in [('ct',-1),('c0p',1)]:
 i=base.index(target); j=base.index('base');res=-(-1)**(j-i-1)
 seq=[q for q in base if q not in [target,'base']]
 desired=[q for q in ['c0','c0p','ct','c1','cR','b','eta','xi','E0','Et','ER','Ep','G','psi','St','SR'] if q in seq]
 inv=sum(desired.index(seq[i])>desired.index(seq[j]) for i in range(len(seq))for j in range(i+1,len(seq)))
 assert res*(-1)**inv==expected
F,rr=field('r',QQ);X,xx=field('t',QQ)
def ev(expr,arr,field):
 num,den=s.fraction(expr)
 def q(poly):
  val=field.zero
  for powers,c in s.Poly(poly,a,p,t,domain=QQ).terms():
   one=field(c)
   for z,n in zip(arr,powers):one*=z**n
   val+=one
  return val
 return q(num)/q(den)
def av(expr,arr,xx,F):return sum((ev(expr,(a,p,xx),F)for a,p in arr),F.zero)/len(arr)
cyc=[]
for k in range(4):
 y=1-xx if k%2 else xx;ps=[X(-1),X(2)]
 for j in range(k):ps=[1-y/t for t in ps];y=1-y
 cyc.append(ps)
xl=4*rr/(1+rr)**2;xr=1-xl;T=lambda p:(p*rr+p+rr-1)/(p*(rr+1));TG=lambda p:4*rr/((rr+1)*(p*rr-p+rr+1));orb=[F(-1),F(QQ(1,2)),F(2)]
left=[(T(u),TG(v)) for u in orb for v in orb];right=[((u-xl)/u,(v-xl)/v) for u,v in left];xp=4*(1-rr)/(1+rr)**3;al0=1/rr+2*rr/(1-rr*rr);ar0=-2/(1-rr*rr)
for trans in [False,True]:
 M=(p-1)**2 if trans else (p-2*t)*(p-1)**2/p
 def G(C):
  Z=C*E*P*M;return s.factor((2*s.diff(Z,A)+s.diff(Z,d)+s.diff(Z,B)).subs({A:a,d:a,B:a})*K)
 Fx=G(Cx);Fd=G(Cd);Fx=s.factor(Fx+Fx.xreplace({a:p,p:a}));Fd=s.factor(Fd+Fd.xreplace({a:p,p:a}))
 Aatt=s.Integer(1) if trans else (p-2*t)/p
 assert s.factor(s.limit(Fx,a,1)+Aatt/t)==0 and s.factor(s.limit(Fd,a,1)-Aatt)==0
 C=av(Fx,cyc,xx,X)+av(Fd,cyc,xx,X)/xx
 L=av(Fx,left,xl,F)*xp+av(Fd,left,xl,F)*al0
 R=-av(Fx,right,xr,F)*xp+av(Fd,right,xr,F)*ar0
 c=C.as_expr();l=L.as_expr();r0=R.as_expr()
 if trans:
  assert c==0 and s.factor(l-r0)==0 and s.factor(l-2/(1-s.Symbol('r')**2))==0
  print('PASS exact transverse compact zero and equal oriented-opposite tails',flush=True)
 else:
  z=s.Symbol('r');t=s.Symbol('t');J3c=(9*t**6-27*t**5+9*t**4+27*t**3+3*t*t-21*t-22)/(72*t*t*(t-2)*(t-1)**2*(t+1));J3t=(1121931*z**10+236196*z**9-204849*z**8+224532*z**7+953946*z**6+183996*z**5+26298*z**4-11844*z**3-2933*z*z-48*z+7)/(4*(z-1)*(z+1)**3*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
  assert s.factor(c-8*J3c)==0 and s.factor(l-4*J3t)==0 and s.factor(r0+l)==0
  assert s.limit(l,z,0)==7 and s.limit(r0,z,0)==-7
  print('PASS exact longitudinal 8*J3c, oriented tails sum8*J3t, no retained log',flush=True)
  import mpmath as m;m.mp.dps=30
  for alpha in [3,5,8]:
   r0=m.mpf(1)/(4*alpha*alpha);t0=4*r0/(1+r0)**2
   val=m.quad(s.lambdify(t,c,'mpmath'),[t0,.5,1-t0])+2*m.quad(s.lambdify(z,l,'mpmath'),[0,r0])
   print('alpha',alpha,'raw longitudinal density integral',val,flush=True)
# Actual attached Y alternative; both inherited NS mates on daughter.
r=s.Symbol('r',positive=True);alpha=s.Symbol('alpha',positive=True);tl=4*r/(1+r)**2;tr=1-tl;a0=4*r/(alpha*(1-r*r));ar0=(1-r)/(alpha*(1+r));Aleft=(1+r)*(1+3*r)/(8*r);Aright=(1+r)/(2*(1-r));L=s.factor((1-2*tl*Aleft)*(s.diff(a0,r)/a0-s.diff(tl,r)/tl));R=s.factor((1-2*tr*Aright)*(s.diff(ar0,r)/ar0-s.diff(tr,r)/tr))
assert s.factor(L+4*r/((1-r)*(1+r)**2))==0 and s.factor(R+L)==0
prim=2*s.log((1-r)/(1+r))+4*r/(1+r);assert s.factor(s.diff(prim,r)-2*L)==0
# Momentum form factor L=a0/(4t) is equal across the two oriented tails.
assert s.factor(a0/(4*tl)-ar0/(4*tr))==0 and s.factor(a0/(4*tl)-(1+r)/(4*alpha*(1-r)))==0
print('PASS attached-Y compatible cut comparison and exact common momentum form factor',flush=True)
