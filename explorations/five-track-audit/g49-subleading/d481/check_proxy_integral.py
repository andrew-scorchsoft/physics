import sympy as s
r,x,p,q,a=s.symbols('r x p q a',positive=True)
N=-p**3*q**2+p**3*q*x*x+p**3*q*x-p**3*x*x-p*p*q**3-2*p*p*q*q*x*x+4*p*p*q*q*x+2*p*p*q*q-2*p*p*q*x*x-3*p*p*q*x+2*p*p*x*x+p*q**3*x*x+p*q**3*x-2*p*q*q*x*x-3*p*q*q*x+2*p*q*x**3+2*p*q*x*x-p*x**3-q**3*x*x+2*q*q*x*x-q*x**3
V=-N/(4*p*q*x*(p-q)**2*(x-1));W=(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
cyc=[]
for k in range(4):
 y=1-x if k%2 else x;ps=[s.Integer(-1),s.Integer(2)]
 for j in range(k):ps=[1-y/t for t in ps];y=1-y
 cyc.append(ps)
def av(F,arr,xx):return s.factor(sum(s.cancel(F.subs({p:u,q:v,x:xx},simultaneous=True)) for u,v in arr)/len(arr))
Vc=av(V,cyc,x);Wc=av(W,cyc,x);Lc=s.factor(Wc+(Vc+s.Rational(1,8))/x)
xl=4*r/(1+r)**2;xr=1-xl
T=lambda p:(p*r+p+r-1)/(p*(r+1))
TG=lambda p:4*r/((r+1)*(p*r-p+r+1))
orb=[s.Integer(-1),s.Rational(1,2),s.Integer(2)]
left=[(T(u),TG(v)) for u in orb for v in orb];right=[((u-xl)/u,(v-xl)/v) for u,v in left]
print('assembling tails...',flush=True)
Vl=av(V,left,xl);Wl=av(W,left,xl);Vr=av(V,right,xr);Wr=av(W,right,xr)
print('V_l',Vl,'W_l',Wl,'V_r',Vr,'W_r',Wr,flush=True)
al=4*r/(a*(1-r*r));ar=(1-r)/(a*(1+r))
fl=s.factor(Wl*s.diff(xl,r)+(Vl+s.Rational(1,8))*s.diff(al,r)/al)
fr=s.factor(Wr*s.diff(xr,r)+(Vr+s.Rational(1,8))*s.diff(ar,r)/ar)
f=s.factor(fl-fr)
print('Lc',Lc,'tail',f,'taillimit',s.limit(f,r,0),flush=True)
# Verify no lower tail pole, exact log compensation on actual symmetric q cutoff.
assert s.limit(Vl,r,0)==s.limit(Vr,r,0)==-s.Rational(1,8)
assert s.limit(r*f,r,0)==0
Jleft=a**-2;Jright=16*(4*a*a*r)/(-4*a*a+4*a*a*r)**2
assert s.factor(al*Jleft-ar*Jright)==0
assert s.factor(Jright - r/(a*a*(1-r)**2)*4)==0
# Both terms integrated in r with the proper right traversal sign. Numerical
# evaluations are only of the exact rational lower form, not a full sewing proof.
import mpmath as m
m.mp.dps=50
flam=s.lambdify(r,f,'mpmath'); Llam=s.lambdify(x,Lc,'mpmath')
for alpha in [3,5,8,16]:
 r0=m.mpf(1)/(4*alpha*alpha);x0=4*r0/(1+r0)**2
 integ=(m.quad(Llam,[x0,.5,1-x0])+m.quad(flam,[0,r0]))/4
 print('alpha',alpha,'candidate J',m.nstr(integ,35),flush=True)
