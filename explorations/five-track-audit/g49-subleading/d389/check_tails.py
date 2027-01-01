import sympy as s
import mpmath as mp
mp.mp.dps=70
a=mp.mpf('1.7')
def integral(b): return mp.quad(lambda t:t**6*mp.exp(-a*t*t-b/t)/2,[0,b,mp.sqrt(b),1,mp.inf])
def series(b,N=50):
 out=mp.mpc(0)
 for n in range(N+1):
  if n>=7 and n%2:
   j=(n-7)//2
   out+=(-1)**(n+j)*a**j*b**n/(4*mp.factorial(n)*mp.factorial(j))*(mp.digamma(j+1)+2*mp.digamma(n+1)-mp.log(a)-2*mp.log(b))
  else: out+=(-1)**n*b**n*a**((mp.mpf(n)-7)/2)*mp.gamma((mp.mpf(7)-n)/2)/(4*mp.factorial(n))
 return out
for b in map(mp.mpf,['.01','.1','.4','1.0']): assert abs(series(b)-integral(b))<mp.mpf('1e-60')
for b in map(mp.mpf,['.001','.0001']):
 e=mp.mpf('1e-50');jump=series(mp.mpc(-b,e))-series(mp.mpc(-b,-e));leading=2j*mp.pi*(-b)**7/(2*mp.factorial(7))
 assert abs(jump/leading-1)<mp.mpf('1e-7')
# Exact adverse higher-degree mark: shift n=7 to n=8 for R, then six -Laplacians.
z=s.symbols('z',positive=True)
f=-z**8*s.log(z)/(2*s.factorial(8))
for _ in range(6): f=-z*s.diff(f,z,2)-3*s.diff(f,z)
assert s.expand(f).coeff(s.log(z))==-37800*z**2
# Half-order fixed-M scaling and finite moment threshold.
g,M=s.symbols('g M',positive=True)
for n in range(3):
 p=4+2*n
 for j in range(4):
  for r in range(4):
   m=r+2*j-1
   for u in range(4):
    ss=s.Rational(u,2)
    assert s.Rational(p-1+m-r,2)-ss/2>0
    raw=g**j*(g/(16*s.pi**3))**(-s.Rational(m-r,2)+ss/2)*(g**(-s.Rational(1,2))/M**2)**ss
    assert not s.simplify(raw/(s.sqrt(g)*M**(-u))).has(g)
x,L,k=s.symbols('x L k',positive=True)
f=s.integrate(s.exp(-x**2/L**2)*s.cos(k*x),(x,0,s.oo))*2/(s.sqrt(s.pi)*L)
assert s.simplify(f-s.exp(-L**2*k**2/4))==0
assert s.limit(f,L,s.oo)==0 and f.subs(k,0)==1
print('Mellin tail, adverse marked weight, physical moment scaling, escaping-source control: PASS')
# Independent adverse-branch numerical check of the full radial integral.
mp.mp.dps=110;a=mp.mpf('1.7')
J=lambda b:mp.factorial(6)/2*mp.quad(lambda t:t*mp.exp(-a*t*t-b/t)*mp.laguerre(6,2,b/t),[0,b,mp.sqrt(b),1,mp.inf])
bs=list(map(mp.mpf,['1e-10','1e-20','1e-30']))
rs=[(J(b)-5040/a+15120*mp.sqrt(mp.pi/a)*b)/b**2 for b in bs]
assert all(abs((rs[i]-rs[i-1])/mp.log(bs[i]/bs[i-1])+37800)<mp.mpf('1e-6') for i in (1,2))
print('Adverse-branch radial numerical coefficient: PASS')
