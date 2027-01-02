import sympy as s
import pickle
from pathlib import Path
x,R,p,q,b1,b2,a1,a2,d1,d2,DP,BP=s.symbols('x R p q b1 b2 a1 a2 d1 d2 DP BP',nonzero=True)
vd=lambda z:s.prod(z[i]-z[j] for i in range(len(z)) for j in range(i+1,len(z)))
rank={'c':0,'b':1,'eta':2,'xi':3}
eta=s.factor(-s.det(s.Matrix([[1/(e-x)**2,1/(e-1)**2,1] for e in [s.Integer(0),a1,a2]])))
phi=(x-1)**-4*(x-d1)**4*(x-d2)**4*(1-d1)**4*(1-d2)**4*(d1-d2)**-4
def ratio(F,u):return s.factor(s.diff(F,u)/F)
def mix(F,u,v):return s.factor(s.diff(ratio(F,u),v))
EA1=ratio(eta,a1);EA2=ratio(eta,a2);E12=mix(eta,a1,a2)
PD1=ratio(phi,d1);PD2=ratio(phi,d2);P12=mix(phi,d1,d2)
sub={a1:p,d1:p,b1:p,a2:q,d2:q,b2:q}
def calc(word,target):
 # External literal order, X+2 split ghosts, b_ext last; only base c residue.
 B=R if word==1 else s.Integer(1)
 D=[('c',s.Integer(0),'D'),('c',DP,"D'"),('eta',s.Integer(0),'etaD')]
 Ys=[('c',x,'Ys'),('xi',x,'ξs')]
 Yg=[('c',s.Integer(1) if word==1 else R,'Yg'),('xi',s.Integer(1) if word==1 else R,'ξg')]
 Bb=[('c',B,'B'),('c',BP,"B'"),('xi',B,'ξB')]
 g=D+Ys+(Yg+Bb if word==1 else Bb+Yg)+[('eta',a1,'η1'),('b',b1,'b1'),('eta',a2,'η2'),('b',b2,'b2'),('b',0,'base')]
 j=next(i for i,z in enumerate(g) if z[2]==target);base=len(g)-1
 res=-(-1)**(base-j-1);g=[z for i,z in enumerate(g) if i not in (j,base)]
 sig=(-1)**sum(rank[g[i][0]]>rank[g[j][0]] for i in range(len(g)) for j in range(i+1,len(g)))
 cs=[z[1] for z in g if z[0]=='c'];bs=[z[1] for z in g if z[0]=='b']
 bc=vd(cs)*vd(bs)/s.prod(C-b for C in cs for b in bs)
 if DP in cs:bc=s.diff(bc,DP).subs(DP,0)
 if BP in cs:bc=s.diff(bc,BP).subs(BP,B)
 bc=s.factor(s.limit(bc/R**2,R,s.oo))
 log1=2*EA1+PD1+ratio(bc,b1);log2=2*EA2+PD2+ratio(bc,b2)
 log12=4*E12+P12+mix(bc,b1,b2)
 # compute ratios after coincident split substitutions separately
 Z=s.factor((bc*eta*phi).subs(sub,simultaneous=True))
 l1=s.factor(log1.subs(sub,simultaneous=True));l2=s.factor(log2.subs(sub,simultaneous=True))
 l12=s.factor(log12.subs(sub,simultaneous=True))
 # Two PCO coefficients +1/16; literal raw base b. All φ charges even.
 return s.factor(res*sig*Z*(l1*l2+l12)/16)

out={}
for word in [1,2]:
 for target in ['Ys',"D'","B'"]:
  out[(word,target)]=calc(word,target)
assert out[(1,"B'")]==out[(2,"B'")]==s.Rational(1,16)
from sympy.polys.fields import field
from sympy import QQ
r,x,p,q,a=s.symbols('r x p q a',real=True)
co={k:v.subs({z:{'x':x,'p':p,'q':q}[z.name] for z in v.free_symbols if z.name in ('x','p','q')},simultaneous=True) for k,v in out.items()}
F,rr=field('r',QQ);X,xx=field('x',QQ)
def evalfrac(expr,values,field):
 num,den=s.fraction(expr)
 def ev(poly):
  val=field.zero
  for powers,c in s.Poly(poly,p,q,x,domain=QQ).terms():
   one=field(c)
   for z,n in zip(values,powers):one*=z**n
   val+=one
  return val
 return ev(num)/ev(den)
def av(expr,arr,xv,field):
 return sum((evalfrac(expr,(p,q,xv),field)for p,q in arr),field.zero)/len(arr)
cyc=[]
for k in range(4):
 y=1-xx if k%2 else xx;ps=[X(-1),X(2)]
 for j in range(k):ps=[1-y/t for t in ps];y=1-y
 cyc.append(ps)
xl=4*rr/(1+rr)**2;xr=1-xl
T=lambda p:(p*rr+p+rr-1)/(p*(rr+1));TG=lambda p:4*rr/((rr+1)*(p*rr-p+rr+1))
orb=[F(-1),F(QQ(1,2)),F(2)]
left=[(T(u),TG(v)) for u in orb for v in orb];right=[((u-xl)/u,(v-xl)/v) for u,v in left]
xp=4*(1-rr)/(1+rr)**3
al=[1/rr+2*rr/(1-rr*rr),1/rr-1/(1-rr)-3/(1+rr),-2/(1-rr*rr),2/(1-rr*rr)]
ar=[al[2],al[1],al[0],al[3]]
cent=[];tails=[]
for word in [1,2]:
 fx=co[(word,'Ys')];fd=co[(word,"D'")];fb=co[(word,"B'")];idx=3 if word==1 else 2
 C=av(fx,cyc,xx,X)+av(fd,cyc,xx,X)/xx+(X.zero if word==1 else -av(fb,cyc,xx,X)/(1-xx))
 L=av(fx,left,xl,F)*xp+av(fd,left,xl,F)*al[0]+av(fb,left,xl,F)*al[idx]
 R=-av(fx,right,xr,F)*xp+av(fd,right,xr,F)*ar[0]+av(fb,right,xr,F)*ar[idx]
 c=C.as_expr().subs(s.Symbol("x"),x);l=L.as_expr().subs(s.Symbol("r"),r);r0=R.as_expr().subs(s.Symbol("r"),r);f=(L-R).as_expr().subs(s.Symbol("r"),r)
 print(word,'center',c,flush=True)
 print('left residue',s.limit(r*l,r,0),'right oriented residue',s.limit(-r*r0,r,0),flush=True)
 print(word,'total tail',f,flush=True)
 cent.append(c);tails.append(f)
 if word==2:
  assert s.factor(c+c.subs(x,1-x))==0
  assert f==0
assert s.limit(r*tails[0],r,0)==-s.Rational(1,16)
assert s.limit(tails[0]+1/(16*r),r,0)==-s.Rational(55,16)
print('exact antisymmetry and retained residues PASS',flush=True)
import mpmath as m
m.mp.dps=50
for j,(c,f) in enumerate(zip(cent,tails),1):
 res=s.limit(r*f,r,0);reg=s.factor(f-res/r)
 print('word',j,'raw residue',res,'reg limit',s.limit(reg,r,0),flush=True)
 for alpha in [3,5,8]:
  r0=m.mpf(1)/(4*alpha*alpha);x0=4*r0/(1+r0)**2
  cval=m.quad(s.lambdify(x,c,'mpmath'),[x0,.5,1-x0]);tval=m.quad(s.lambdify(r,reg,'mpmath'),[0,r0])
  val=-cval-tval
  print(alpha,'physical finite',m.nstr(val,35),'ratio',m.nstr(4*val,35),flush=True)
