import sympy as s
import mpmath as mp
x,y,m,n,C,t=s.symbols('x y m n C t',real=True); a=C*((m-n*x)**2+n*n*y*y)/y
L=lambda f:s.simplify(y*y*(s.diff(f,x,2)+s.diff(f,y,2)))
assert s.simplify(L(a)-2*a)==0
assert s.simplify(y*y*(s.diff(a,x)**2+s.diff(a,y)**2)-a*a)==0
f=s.exp(-t*a);assert s.simplify(L(f)-t*t*s.diff(f,t,2)-2*t*s.diff(f,t))==0
y,d,n,u=s.symbols('y d n u',positive=True);x=s.symbols('x',real=True)
f=s.sqrt(y/(2*s.pi*u))*s.exp(2*s.pi*s.I*n*d*x-2*s.pi**2*y*n*n*u-y*d*d/(2*u))
assert s.simplify(L(f)-u*u*s.diff(f,u,2)-2*u*s.diff(f,u))==0
A,B=s.symbols('A B',positive=True)
prim=s.sqrt(s.pi)/(2*s.sqrt(B))*(s.exp(-2*s.sqrt(A*B))*s.erfc(s.sqrt(A*u)-s.sqrt(B/u))-s.exp(2*s.sqrt(A*B))*s.erfc(s.sqrt(A*u)+s.sqrt(B/u)))
assert s.simplify(s.diff(prim,u)+u**(-s.Rational(3,2))*s.exp(-A*u-B/u))==0
for k in range(1,40):
 ds=[d for d in range(1,k+1) if k%d==0]
 c=sum(-1/(4*s.pi*d*s.sqrt(k)) for d in ds if d*d==k)
 assert s.simplify(c-(-1/(4*s.pi*k) if s.integer_nthroot(k,2)[1] else 0))==0
mp.mp.dps=65
for yy in [2,5,20,100,1000]:
 uc=1/(2*mp.pi)
 for kap in [mp.mpf('-.2'),mp.mpf('0'),mp.mpf('.2')]:
  u0=uc*(1+kap/yy)
  aa=2*mp.pi**2*yy;bb=mp.mpf(yy)/2
  direct=mp.quad(lambda zz:mp.sqrt(yy/(2*mp.pi))*zz**mp.mpf('-1.5')*mp.exp(-aa*zz-bb/zz+2*mp.pi*yy),[u0,u0*(1+1/mp.sqrt(yy)),2*u0,mp.inf])
  exact=(mp.erfc(mp.sqrt(aa*u0)-mp.sqrt(bb/u0))-mp.exp(4*mp.sqrt(aa*bb))*mp.erfc(mp.sqrt(aa*u0)+mp.sqrt(bb/u0)))/2
  assert abs(direct-exact)<mp.mpf('1e-48')
print('Fixed torus differential identity, explicit erfc, common/shifted cut checks: PASS')
