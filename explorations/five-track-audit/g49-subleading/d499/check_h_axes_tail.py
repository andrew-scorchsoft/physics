import sys
ORTHO='--ortho' in sys.argv
SECOND='--second' in sys.argv
REPRESENTATIVE='--representative' in sys.argv
from sympy.polys.fields import field
from sympy.polys.domains import QQ
from fractions import Fraction
F,x=field('x',QQ)
N=5 if (int(sys.argv[1])==(1 if SECOND else 4)) else 4 if ORTHO else 3
ZERO=F(0);ONE=F(1)
def fld(v):return F(v) if type(v)!=type(x) else v
class L:
 INF=10**6
 def __init__(self,v=0,c=(),P=None):
  self.v=v; self.c=list(c);self.P=self.INF if P is None else P
  if len(self.c)>N:self.P=min(self.P,v+N)
  self.c=self.c[:min(N,max(0,self.P-v))]
  while self.c and not self.c[0]:self.c.pop(0);self.v+=1
  while self.c and not self.c[-1]:self.c.pop()
  if not self.c:self.v=self.P
 @staticmethod
 def co(a):return a if isinstance(a,L) else L(0,[fld(a)])
 def __bool__(self):return bool(self.c) or self.P<self.INF
 def __neg__(self):return L(self.v,[-a for a in self.c],self.P)
 def __add__(self,b):
  b=L.co(b)
  if not self:return b
  if not b:return self
  v=min(self.v,b.v);P=min(self.P,b.P,v+N if max(self.v+len(self.c),b.v+len(b.c))-v>N else self.INF)
  n=max(0,min(N,P-v,max(self.v+len(self.c),b.v+len(b.c))-v));c=[ZERO]*n
  for y in [self,b]:
   for i,z in enumerate(y.c):
    j=i+y.v-v
    if 0<=j<n:c[j]+=z
  return L(v,c,P)
 __radd__=__add__
 def __sub__(self,b):return self+-L.co(b)
 def __rsub__(self,b):return L.co(b)+-self
 def __mul__(self,b):
  b=L.co(b)
  if not self or not b:return L()
  v=self.v+b.v;P=min(self.P+b.v,b.P+self.v,self.INF)
  n=max(0,min(N,P-v,len(self.c)+len(b.c)-1));c=[ZERO]*n
  if len(self.c)+len(b.c)-1>N:P=min(P,v+N)
  for i,a in enumerate(self.c):
   if a:
    for j,z in enumerate(b.c[:max(0,n-i)]):
     if z:c[i+j]+=a*z
  return L(v,c,P)
 __rmul__=__mul__
 def inv(self):
  assert self.c,('zero/unknown inverse',self.v,self.P)
  c=[ONE/self.c[0]]
  if len(self.c)==1 and self.P==self.INF:return L(-self.v,c)
  N0=min(N,self.P-self.v);P=-self.v+N0
  for n in range(1,N0):
   c.append(-sum((self.c[j]*c[n-j] for j in range(1,min(n+1,len(self.c)))),ZERO)*c[0])
  return L(-self.v,c,P)
 def __truediv__(self,b):return self*L.co(b).inv()
 def __rtruediv__(self,b):return L.co(b)*self.inv()
 def const(self):
  assert self.v>=0 and self.P>0,('not certified',self.v,self.P,self.c[:1])
  return self.c[0] if self.c and self.v==0 else ZERO
qf=L(1,[ONE])
class D:
 def __init__(self,v,d=0):self.v=L.co(v);self.d=L.co(d)
 @staticmethod
 def co(x):return x if isinstance(x,D) else D(x)
 def __add__(self,b):
  b=D.co(b);return D(self.v+b.v,self.d+b.d)
 __radd__=__add__
 def __neg__(self):return D(-self.v,-self.d)
 def __sub__(self,b):return self+-D.co(b)
 def __rsub__(self,b):return D.co(b)+-self
 def __mul__(self,b):
  b=D.co(b);return D(self.v*b.v,self.v*b.d+self.d*b.v)
 __rmul__=__mul__
 def __truediv__(self,b):
  b=D.co(b);return D(self.v/b.v,(self.d*b.v-self.v*b.d)/(b.v*b.v))
 def __rtruediv__(self,b):return D.co(b)/self
def mat(a):return [D.co(i) for i in a]
def M(a,b):return [a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]]
def inv(a):return [a[3],-a[1],-a[2],a[0]]
def delta(a,b):return a[0]*b[1]-a[1]*b[0]
def act(a,p):return (a[0]*p+a[1])/(a[2]*p+a[3])
def radius(a):return (a[0]*a[3]-a[1]*a[2])/(a[3]*a[3])
def A(x,n=0):return {n:L.co(x)} if L.co(x) else {}
def plus(a,b):
 c=a.copy()
 for i,z in b.items():c[i]=c.get(i,L())+z
 return {i:z for i,z in c.items() if z}
def sm(a,s):return {i:z*s for i,z in a.items() if z*s}
def minus(a,b):return plus(a,sm(b,-1))
def times(a,b):
 c={}
 for i,z in a.items():
  for j,w in b.items():
   if not i&j:c[i|j]=c.get(i|j,L())+z*w
 return {i:z for i,z in c.items() if z}
def invv(a):
 ia=a[0].inv();c=A(ia);b=sm(minus(a,A(a[0])),-ia);p=A(1)
 for k in range(4):p=times(p,b);c=plus(c,sm(p,ia))
 return c
def pw(a,n):
 if n<0:return pw(invv(a),-n)
 v=A(1)
 for i in range(n):v=times(v,a)
 return v
def wickdiff(g,Q):
 ranks={'c':0,'b':1,'e':2,'x':3}
 groups={k:[] for k in ranks}
 sign=1
 for i,(k,z) in enumerate(g):
  groups[k].append(z)
  for j in range(i):
   if ranks[g[j][0]]>ranks[k]:sign=-sign
 c,b,e,h=(groups[k] for k in ['c','b','e','x'])
 if len(c)!=len(b)+3 or len(e)!=2 or len(h)!=2:return {}
 F0=A(sign)
 for i in range(len(c)):
  for j in range(i+1,len(c)):F0=times(F0,minus(c[i],c[j]))
  for j in range(len(b)):F0=times(F0,invv(minus(c[i],b[j])))
 for i in range(len(b)):
  for j in range(i+1,len(b)):F0=times(F0,minus(b[i],b[j]))
 p,q=e;r,P=h;dd=minus(P,A(Q))
 a=times(invv(minus(q,r)),times(invv(minus(p,P)),invv(minus(p,A(Q)))))
 b0=times(invv(minus(p,r)),times(invv(minus(q,P)),invv(minus(q,A(Q)))))
 return times(F0,times(dd,minus(a,b0)))
def wickdiff_inf(g,Q):
 ranks={'c':0,'b':1,'e':2,'x':3}
 groups={k:[] for k in ranks};sign=1
 for i,(k,z) in enumerate(g):
  groups[k].append(z)
  for j in range(i):
   if ranks[g[j][0]]>ranks[k]:sign=-sign
 c,b,e,h=(groups[k] for k in ['c','b','e','x'])
 if len(c)!=len(b)+3 or len(e)!=2 or len(h)!=2:return {}
 if None in c:
  k=c.index(None);sign*=(-1)**k;c.pop(k)
 F0=A(sign)
 for i in range(len(c)):
  for j in range(i+1,len(c)):F0=times(F0,minus(c[i],c[j]))
  for j in range(len(b)):F0=times(F0,invv(minus(c[i],b[j])))
 for i in range(len(b)):
  for j in range(i+1,len(b)):F0=times(F0,minus(b[i],b[j]))
 p,q=e;r,P=h
 if p is None:
  assert Q is not None
  # exact u^-2 coefficient; lower u^-1 term independent of xi' position r, killed by bit2
  aa=invv(minus(q,r));bb=times(r,times(invv(minus(q,P)),invv(minus(q,A(Q)))))
  G=times(minus(P,A(Q)),minus(aa,bb))
 elif Q is None:
  G=minus(times(invv(minus(q,r)),invv(minus(p,P))),times(invv(minus(p,r)),invv(minus(q,P))))
 else:
  dd=minus(P,A(Q));aa=times(invv(minus(q,r)),times(invv(minus(p,P)),invv(minus(p,A(Q)))));bb=times(invv(minus(p,r)),times(invv(minus(q,P)),invv(minus(q,A(Q)))));G=times(dd,minus(aa,bb))
 return times(F0,G)
def vert(x,z,u,v,r,p,q,P,Q,which,fused=0):
 x2=plus(A(x),A(1,1));rr=plus(A(r),A(1,2));a1=plus(A(p),A(2,4));d1=plus(A(p),A(1,4));b1=plus(A(p),A(1,4));a2=plus(A(q),A(2,8));d2=plus(A(q),A(1,8));b2=plus(A(q),A(1,8))
 if fused==0:
  phi=[(A(x),-1),(A(z),-1),(None,-1),(A(v),-1),(A(r),-2),(d1,2),(d2,2)]
  g=[('c',A(x)),('c',x2),('c',A(z)),('c',None),('c',A(v)),('c',A(r)),('x',rr),('e',a1),('b',b1),('e',a2),('b',b2),('b',A(0)),('x',A(P))]
  base=11;mask=14 if which=='rad' else 15
 else:
  if fused==2 and which=='v':return L()
  phi=[(A(x),-1),(A(z),-1),(None,1),(A(v),1 if fused==2 else -1),(A(r),-2)]
  if fused==1:phi.append((d2,2))
  g=[('c',A(x)),('c',x2),('c',A(z)),('e',None),('e' if fused==2 else 'c',A(v)),('c',A(r)),('x',rr)]
  if fused==1:g.extend([('e',a2),('b',b2)])
  g.extend([('b',A(0)),('x',A(P))]);base=len(g)-2;mask=(2 if which=='rad' else 3)+(8 if fused==1 else 0)
 j={'v':4,'r':5,'rad':1}[which];sgn=-(-1)**(base-j-1);g=[o for i,o in enumerate(g) if i not in [j,base]]
 F0=A(1)
 for i,(u0,a) in enumerate(phi):
  for v0,b in phi[i+1:]:
   if u0 is not None and v0 is not None:F0=times(F0,pw(minus(u0,v0),-a*b))
 H=times(F0,wickdiff_inf(g,Q));return H.get(mask,L())*sgn/(16*(x-z))
def middle(a):
 q=D(x,1);f1=mat([2,0,1,2*a]);f2=mat([1,2*a,-1,2*a]);f3=mat([1,-2*a,2,0]);G=M(M(f2,mat([0,-q,1,0])),inv(f2));z4=G[0]/G[2];T=mat([1,-z4,1,0])
 maps=[M(M(T,G),f3),M(M(T,G),f1),M(T,f3),M(T,f1)];xx=maps[1][1]/maps[1][3]
 pcs=[[act(T,D(p)),act(M(T,G),D(pp))] for p in [QQ(1,2),2,-1] for pp in [QQ(1,2),2,-1]]
 if SIDE=='R':
  C=mat([1,-xx,1,0]);maps=[M(C,m) for m in maps];maps=maps[1:]+maps[:1];pcs=[[1-xx/z for z in ps] for ps in pcs]
 return maps,pcs
def outer(a,i,par):
 qm,pc=par;f1=mat([2,0,1,2*a]);f2=mat([1,2*a,-1,2*a]);f3=mat([1,-2*a,2,0]);G=M(M(qm[0],mat([0,-qf,1,0])),inv(f2))
 ms=[None]*5;ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1)
 for j in range(1,4):ms[(i+1+j)%5]=qm[j]
 h=[[m[1],m[3]] for m in ms];u0=3 if SECOND else 4; v0=2 if SECOND else 3; yy=4 if SECOND else 2
 A0,B,C=h[0],h[u0 if ORTHO else v0],h[v0 if ORTHO else u0];Bc=delta(B,C);Ba=delta(B,A0)
 N0=[(-1 if ORTHO else 1)*A0[1]*Bc,(1 if ORTHO else -1)*A0[0]*Bc,C[1]*Ba,-C[0]*Ba];mm=[M(N0,m) for m in ms];t=mm[1][1]/mm[1][3];r=mm[yy][1]/mm[yy][3];as0=radius(mm[0]);prim=L()
 return r,t,as0,N0,G,pc,prim
def calc(a,i):
 r,t,as0,N0,G,pc,prim=outer(a,i,middle(a))
 Nn=N0;pmap=M(Nn,G);v=t;z=L.co(-ONE if ORTHO else ONE);u=None;xx=L()
 total=L();items=0
 for pp in (pc[:1] if REPRESENTATIVE else pc):
  for c in ([-1] if REPRESENTATIVE else [QQ(1,2),2,-1]):
   P0,P1=[act(Nn,z).v for z in pp];P2=act(pmap,D(c)).v
   val=L()
   for w,base in [('r',r.d),('v',v.d),('rad',as0.d/as0.v)]:
    a1=vert(xx,z,u,v.v,r.v,P1,P2,P0,u,w)
    a2=vert(xx,z,u,v.v,r.v,0,P2,P1,v.v,w,1)
    a3=vert(xx,z,u,v.v,r.v,0,0,P2,r.v,w,2)
    val-=base*(a1+a2+a3)
   total+=val;items+=1
   print("item",i,items,flush=True)
 cv=(prim-total/items)/(t.v if ORTHO else t.v*(1-t.v))
 print('cv',i,'v',cv.v,'P',cv.P,'coeff',cv.c[:1],'t',t.v.v,t.v.c[:1],flush=True)
 assert cv.v>=0 and cv.P>0
 if not REPRESENTATIVE:
  nn=[0,2 if SECOND else 3];dd=1 if SECOND else 4
  if i not in nn:
   if i==dd:
    if SECOND:
     target=((x*x+1296)/(16*x*(x*x-1296)) if SIDE=='L' else -9/(2*x*x-2592)) if ORTHO else ((x+36)/(32*x*(x-36)) if SIDE=='L' else 0)
    elif ORTHO:target=0
    else:
     EL=-(19*x**10+144*x**9-7088*x**8-9216*x**7+24231424*x**6+221257728*x**5+1548066816*x**4-16625958912*x**3-156370010112*x*x-75676778496*x+557256278016)/(1152*(x-36)*(x-12)*(x-4)**2*(x+4)**2*(x+12)*(x+36)**3)
     ER=(19*x**10+144*x**9-1904*x**8+364032*x**7+30037504*x**6+155566080*x**5+390832128*x**4-14810480640*x**3-123882504192*x*x-89436192768*x+309586821120)/(1152*(x-36)*(x-12)*(x-4)**2*(x+4)**2*(x+12)*(x+36)**3)
     target=EL if SIDE=='L' else ER
   else:
    # mixed pair same exact shapes as D490, reflected cyclic partner.
    first = i==(3 if SECOND else 1)
    if ORTHO:
     F1=(x**7+9*x**6+1296*x**5+11376*x**4-17664*x**3-370944*x*x+995328*x+2985984)/(288*x**7-382464*x**5+12017664*x**3-95551488*x)
     F2=(-x**7-648*x**5-3072*x**3-829440*x)/(2*x**8-144*x**7-64*x**6+191232*x**5-3358720*x**4-6008832*x**3+107495424*x*x+47775744*x-859963392)
     target=F2 if first==(SIDE=='L') else F1
    else:
     F1=(x**8+27*x**7+972*x**6+35280*x**5-427200*x**4-264960*x**3+14349312*x*x+32845824*x-107495424)/(288*x**8-31104*x**7+1110528*x**6-12441600*x**5-35758080*x**4+422019072*x**3+286654464*x*x-3439853568*x)
     target=-F1 if first==(SIDE=='L') else F1
   assert cv.const()==target
 print('PASS')
import sys
SIDE=sys.argv[2];print('side',SIDE,flush=True);calc(3,int(sys.argv[1]))
