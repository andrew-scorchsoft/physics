import sympy as s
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

# Cyclic average at the compact midpoint. All endpoints/local radius maps unaltered.
a,b=s.symbols('a b',real=True); xv=s.Rational(1,2)
vals=[]
for k in range(4):
 y=xv; ps=[a,b]
 for j in range(k): ps=[1-y/t for t in ps]; y=1-y
 one=0
 for word in [1,2]:
  fx=out[(word,'Ys')];fd=out[(word,"D'")];fb=out[(word,"B'")]
  expr=fx+fd/x-(fb/(1-x) if word==2 else 0)
  one+=(1 if word==1 else -1)*expr.subs({p:ps[0],q:ps[1],x:xv},simultaneous=True)
 vals.append(one)
avg=s.factor(sum(vals)/4)
base={a:-1,b:2}
assert avg.subs(base)==s.Rational(1237,432)
assert s.diff(avg,a).subs(base)==-s.Rational(62635,10368)
assert s.diff(avg,b).subs(base)==s.Rational(28885,10368)
print('PASS actual cyclic compact PCO variation')
