import mpmath as m
import sympy as s
m.mp.dps=45
u,v,A=s.symbols('u v A',positive=True)
prim=(-1/(v*u)-2*s.log(u)/v**2+u/v**3)/8
assert s.simplify(s.diff(prim,u)-(v-u)**2/(8*v**3*u**2))==0
f=s.simplify(prim.subs(u,v)-prim.subs(u,A/v))
assert s.simplify(f-(1/A+(2*s.log(A)-4*s.log(v))/v**2-A/v**4)/8)==0
Pv=(v/A+(-2*s.log(A)+4*s.log(v)+4)/v+A/(3*v**3))/8
assert s.simplify(s.diff(Pv,v)-f)==0
assert s.simplify(Pv.subs(v,s.sqrt(A))-s.Rational(2,3)/s.sqrt(A))==0
q=s.symbols('q',real=True)
PQ=s.exp(q)/4-s.Rational(2,3)+s.exp(-q)/2-s.exp(-3*q)/12
assert s.simplify(s.diff(PQ,q)-s.exp(-q)*s.sinh(q)**2)==0 or s.simplify(s.diff(PQ,q)-s.exp(-q)*s.sinh(q).rewrite(s.exp)**2)==0
# independent numerical finite parts via actual quadratures
L=m.mpf(1000)
Lv=m.quad(lambda x:(L/(1-x*x)+(-2*m.log(1-x*x)+4*m.log(L)+4)/L+(1-x*x)/(3*L**3))/8-2/(3*m.sqrt(1-x*x)),[-.5,.5])
fv=Lv-L*m.log(3)/8
Q=m.mpf(12)
Iq=m.quad(lambda q:m.exp(-q)*m.sinh(q)**2,[0,1,6,Q])*m.pi/3
fq=Iq-m.pi/12*m.exp(Q)
assert abs(fv+2*m.pi/9)<.005
assert abs(fq+2*m.pi/9)<1e-5
print('exact two-cut finite part',m.nstr(-2*m.pi/9,30),'restored',m.nstr(-8*m.pi**3/9,30))
# natural adapted trace cutoff, exact r integration
def radial_exact(x,L):
 c=1+x*x;r0=m.sqrt(1-x*x);r1=L+m.sqrt(L*L-c)
 def fun(r):
  return L/(2*c)*(m.log(r)-m.log(r*r+c)/2)+2/(3*r)+(m.log(r)-c/(2*r*r))/(4*L)-(r*r/2+3*c*m.log(r)-3*c*c/(2*r*r)-c**3/(4*r**4))/(96*L**3)
 return fun(r1)-fun(r0)
coef=m.quad(lambda x:m.log(2/(1-x*x))/(4*(1+x*x)),[-.5,.5])
errors=[]
for L in (100,1000,10000):
 I=m.quad(lambda x:radial_exact(x,m.mpf(L)),[-.5,.5])
 errors.append(abs(I-L*coef+2*m.pi/9))
assert errors[2]<errors[1]<errors[0] and errors[2]<.001
print('adapted trace cutoff finite errors', [m.nstr(x,8) for x in errors])
# paired reduced-cone cancellation and exact value before any separate FP
D=s.exp(2*q)/4
assert s.simplify(s.exp(q)*(1-(1-1/(4*D))**2)-(2*s.exp(-q)-s.exp(-3*q)))==0
c1=m.quad(lambda x:1/m.sqrt(1-x*x),[0,m.mpf('.5')])
c2=m.quad(lambda q:m.exp(q),[-m.inf,0])+m.quad(lambda q:2*m.exp(-q)-m.exp(-3*q),[0,m.inf])
assert abs(c1*c2-4*m.pi/9)<m.mpf('1e-40')
assert abs(-8*m.pi**2*(-m.mpf(3)/2)*(m.pi**2*c1*c2)-16*m.pi**5/3)<m.mpf('1e-39')
print('paired cone integral (no separate FP)',m.nstr(m.pi**2*c1*c2,22),'candidate coefficient',m.nstr(16*m.pi**5/3,22))
