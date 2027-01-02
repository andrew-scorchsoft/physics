"""D517 spinwise elliptic identity, actual neutral B.1 inherited PCO orbit."""
import mpmath as m
from fractions import Fraction as F
m.mp.dps=70

def funcs(lam):
 q=m.sqrt(lam)
 th=lambda n,s:m.jtheta(n,m.pi*s,q)
 E=lambda s:th(1,s)/(m.pi*m.jtheta(1,0,q,1))
 D=lambda n,s:m.pi*m.jtheta(n,m.pi*s,q,1)/th(n,s)
 return th,E,D

# Exact pointwise identity independent of spin-placement commonality.
for lam in map(m.mpf,(".04",".003",".00001")):
 th,E,L=funcs(lam)
 for nu in (2,3,4):
  for s in (m.mpf(".19")+.12j,m.mpf(".37")+.23j):
   lhs=m.diff(lambda x:L(1,x),s,2)*E(s)**2*th(nu,0)**6/th(nu,s)**2
   rhs=-2*th(nu,0)**4*(L(nu,s)-L(1,s))
   assert abs(lhs-rhs)<m.mpf('1e-58')*max(1,abs(rhs))

alpha=m.mpf(3)
def geom(Q,g):
 y=m.exp(g); A=m.exp(g/2)/alpha; Ai=A/y;b=1/(2*alpha)
 u=A*Ai*Q;v=b*b*Q
 ff=(1-u-v+m.sqrt((1-u-v)**2-4*u*v))/2
 X=b*A*Q/ff;ri=-X;ro=-y/X;K=(1-ri)/(1-ro)
 lam=u/(ff+u)**2;eta=K*(y-ro)/(y-ri)
 Om=lambda p:K*(p-ro)/(p-ri)
 Omw=lambda w:K*(1-(b-Ai*ro)*w)/(1-(b-Ai*ri)*w)
 return y,lam,eta,K,Om,Omw

def fullspin(Q,g,orbit=True):
 y,lam,eta,K,Om,Omw=geom(Q,g); th,E,L=funcs(lam);z=m.log(eta)/(2j*m.pi)
 f2=th(2,0)/th(2,z)*(L(1,z)+4j*m.pi*sum((1-eta**(-2*j))*K**(2*j)/(1-lam**(2*j)) for j in range(1,35)))
 fs={2:f2}
 for n in (3,4):
  sites=[-1,m.mpf('.5'),2] if orbit else [2]
  vals=[]
  for p0 in sites:
   s=m.log(Om(m.sqrt(y)*p0))/(2j*m.pi)
   vals.append(E(s-z)/(E(s)*E(z))*th(n,s)/th(n,s-z))
  fs[n]=sum(vals)/len(vals)
 A={n:(1 if n==3 else -1)*th(n,0)**2*th(n,z/2)**2 for n in (2,3,4)}
 assert abs(sum(A.values()))<m.mpf('1e-62')
 raw=sum(A[n]*fs[n] for n in (2,3,4))
 return raw,lam,z

# Actual inherited pure cubic orbit at the limit; R actual local contour.
for Q in map(m.mpf,(".04",".000001",".000000001")):
 y,lam,eta,K,Om,Omw=geom(Q,m.mpf(0));th,E,L=funcs(lam)
 assert abs(Om(-1)+1)<m.mpf('1e-65')
 assert abs(Om(m.mpf('.5'))*Om(2)-1)<m.mpf('1e-65')
 for n in (3,4):
  vals=[L(n,m.log(Om(p))/(2j*m.pi))-L(1,m.log(Om(p))/(2j*m.pi)) for p in (-1,m.mpf('.5'),2)]
  assert abs(sum(vals))<m.mpf('1e-62')
 # R local mean: use direct angular quadrature, not a uniform torus contour.
 # Q small and old radius .5 is safely λ<|Ω|<1.
 def f_R(a):
  w=m.mpf('.5')*m.exp(2j*m.pi*a);s=m.log(Omw(w))/(2j*m.pi)
  return L(2,s)-L(1,s)
 mean=m.quad(f_R,[0,.25,.5,.75,1])
 assert abs(mean)<m.mpf('1e-52'),mean
 for g in map(m.mpf,(".03",".01",".003",".001")):
  raw,la,z=fullspin(Q,g)
  scaled=abs(raw)/(m.sqrt(la)*g)
  assert scaled<100
  print("Q",m.nstr(Q,4),"g",m.nstr(g,4),"full normalized remainder",m.nstr(scaled,12))
 # Non-symmetric NS cloud shows the actual finite primitive is not
 # assumed zero before pairing; use direct inherited site 2.
 y,la,et,K,Om,Omw=geom(Q,m.mpf(0));th,E,L=funcs(la)
 sp=m.log(Om(2))/(2j*m.pi)
 Dsum=sum((1 if n==3 else -1)*th(n,0)**4*(L(n,sp)-L(1,sp)) for n in (3,4))
 assert abs(Dsum)>m.mpf('1e-30')
 val,_,_=fullspin(Q,m.mpf("1e-8"),orbit=False)
 assert abs(val-Dsum)<m.sqrt(la)*m.mpf('1e-6')
 print("asymmetric inherited finite /sqrtλ",m.nstr(Dsum/m.sqrt(la),16))

# Fixed-volume amplitude signs and common unordered self-sew factor.
A3=F(-1,4); prop=F(-2); tad=F(-1,2); raw=F(-1,4)
assert A3*prop*tad==raw
half=F(1,2)
assert half*A3*prop*tad==half*raw
assert -half*raw+half*A3*prop*tad==0
print("PASS spinwise elliptic identity, real B.1 orbit and R contour, uniform neutral pole cancellation diagnostic, paired sign")
