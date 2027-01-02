import sympy as S
from collections import defaultdict
# Even coords x,lambda*,c*,spectator*; odd coords x*,lambda,c,spectator.
x,Ls,cs,zs,gamma,C,k,kap,u,f,beta=S.symbols('x Ls cs zs gamma C k kap u f beta',nonzero=True)
a=S.Function('a')(x); ell=S.diff(a,x)/a; K=2*k/C; m=2*kap*u/C
odd=['xs','lambda','c','z']; pos={i:j for j,i in enumerate(odd)}
class E:
 def __init__(self,d=0):
  self.d=d.d.copy() if isinstance(d,E) else d if isinstance(d,dict) else {():S.sympify(d)}
 def __add__(self,o):
  out=defaultdict(lambda:0,self.d)
  for t,v in E(o).d.items():out[t]+=v
  return E(dict(out))
 __radd__=__add__
 def __neg__(self):return E({t:-v for t,v in self.d.items()})
 def __sub__(self,o):return self+-E(o)
 def __rsub__(self,o):return E(o)+-self
 def __mul__(self,o):
  out=defaultdict(lambda:0)
  for t,v in self.d.items():
   for b,w in E(o).d.items():
    if set(t)&set(b):continue
    sig=(-1)**sum(pos[z]>pos[y] for z in t for y in b)
    out[tuple(sorted(t+b,key=pos.get))]+=sig*v*w
  return E(dict(out))
 __rmul__=__mul__
 def diff(self,q,right=False):
  if q not in odd:return E({t:S.diff(v,q) for t,v in self.d.items()})
  out=defaultdict(lambda:0)
  for t,v in self.d.items():
   if q not in t:continue
   i=t.index(q); sig=(-1)**((len(t)-1-i) if right else i)
   out[t[:i]+t[i+1:]]+=sig*v
  return E(dict(out))
 def eq(self,o):return all(S.simplify(v)==0 for v in (self-E(o)).d.values())
xs,lam,c,z=[E({(j,):S.Integer(1)}) for j in odd]
pairs=[(x,'xs'),('lambda',Ls),('c',cs),('z',zs)]
def BV(A,B):
 A,B=E(A),E(B)
 return sum((A.diff(q,True)*B.diff(qs)-A.diff(qs,True)*B.diff(q) for q,qs in pairs),E())
def Delta(A):
 A=E(A);return sum(((1 if q not in odd else -1)*A.diff(qs).diff(q) for q,qs in pairs),E())
xHs=xs-ell*c*cs;cH=a*c;cHs=E(cs/a)
assert BV(cH,cHs).eq(1) and BV(x,xHs).eq(1)
assert BV(cH,xHs).eq(0) and BV(xHs,cHs).eq(0)
FH=K*gamma*Ls*xs;FR=K*gamma*Ls*xHs
assert Delta(FH).eq(0) and Delta(FR).eq(K*gamma*Ls*ell)
assert BV(S.log(a),FR).eq(Delta(FR))
S0=E(-C*x*x/4+kap*x*u)
assert BV(S0,FH).eq(-gamma*Ls*k*(x-m))
assert (BV(S0+S.log(a),FR)-Delta(FR)).eq(BV(S0,FH))
# Actual spectator quartic generator component from the degree-two transgression.
F4=f*zs*z*c*xs
assert BV(S0,F4).eq((-C*x/2+kap*u)*f*zs*z*c)
assert Delta(F4).eq(-f*c*xs)
# Exact Gaussian source tilt a=e^(beta*x), Var_H=-2/C, along common rotated contour.
Zratio=S.exp(-beta*m-beta**2/C)
rawmean=S.simplify(-S.diff(S.log(Zratio),beta))
assert S.simplify(rawmean-m-2*beta/C)==0
assert S.simplify(k*(m-rawmean)+K*beta)==0
print('PASS canonical map, BV bracket/Delta, actual EOM quartet generator and exact shifted Gaussian covariance')
