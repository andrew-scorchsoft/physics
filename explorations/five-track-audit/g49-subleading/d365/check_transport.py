import sympy as s
import mpmath as mp
t,b,y,g,x=s.symbols('t b y g x', real=True, positive=True)
I=s.I
c=I*b/s.sqrt(2)
tau=x+I*y
Y=y/(1-c*t)
bar=tau-2*I*Y
X=(tau+bar)/2
assert s.simplify(s.diff(bar,t,2)-I/Y*s.diff(bar,t)**2)==0
assert s.simplify(s.diff(1/Y,t,2))==0
assert s.simplify(X.diff(t).subs(t,0)-b*y/s.sqrt(2))==0
assert s.simplify(Y.diff(t,2).subs(t,0)+b*b*y)==0
assert s.simplify(X.diff(t,2).subs(t,0)-I*b*b*y)==0
ql=s.exp(2*s.pi*I*(x+b*y*t/s.sqrt(2)+I*y*s.exp(c*t)))
q=s.exp(2*s.pi*I*tau)
assert s.simplify(ql.diff(t,2).subs(t,0)-s.pi*b*b*y*q)==0
for r in [0,s.Rational(1,2),1,2,s.Rational(-1,2)]:
    fl=ql*(y*s.exp(c*t))**(-r)
    fg=q*Y**(-r)
    expect=b*b*y*q*(-r*y**(-r-1)/2+s.pi*y**(-r))
    assert s.simplify((fl-fg).diff(t,2).subs(t,0)-expect)==0
    assert s.simplify(fg.diff(t,2).subs(t,0)+b*b*r*(r-1)*q*y**(-r)/2)==0
Z=Y/y
assert s.simplify((Z**2).diff(t,2).subs(t,0)-6*c*c)==0
assert s.simplify((Z**-2).diff(t,2).subs(t,0)-2*c*c)==0
assert s.simplify(2*(Z**2).diff(t).subs(t,0)*(Z**-2).diff(t).subs(t,0)+8*c*c)==0
# Actual disk measure change, u=sqrt(omega), yvar=(1-u)/(1+u).
omega=s.symbols("omega", positive=True)
a=s.symbols("a", positive=True)
assert s.simplify(s.diff(2*omega**a/(1-omega),omega)-2*a*omega**(a-1)/(1-omega)-2*omega**a/(1-omega)**2)==0
u,eps,A,B=s.symbols('u eps A B', positive=True)
z=(1-u)/(1+u)
measure=s.factor((1-z*z)/(2*z*z)*(-s.diff(z,u))/(2*u))
assert s.simplify(measure-2/(1-u*u)**2)==0
w=s.symbols('w', positive=True)
raw=s.integrate((1-w*w)/(2*w*w),(w,eps,1))
assert s.simplify(raw-(1/(2*eps)-1+eps/2))==0
delta=4*eps/(1+eps)**2
assert s.simplify(2/delta-1/(2*eps)-1-eps/2)==0
# Regulated beta: Laurent algebra and numerical finite convergence.
mp.mp.dps=60
for aa in [mp.mpf('0.00001'),mp.mpf('0.13'),mp.mpf('0.7')]:
    bb=mp.mpf('1e-20')
    val=2*mp.beta(aa+1,bb-1)+2*aa/bb
    exp=2*aa*(mp.digamma(aa)+mp.euler-1)
    assert abs(val-exp)<mp.mpf('1e-16')
assert abs(2*mp.mpf('1e-8')*(mp.digamma(mp.mpf('1e-8'))+mp.euler-1)+2)<mp.mpf('1e-6')
print('Exact affine geodesic, five normal-contact and Hessian tests, photon LSZ and disk measure/cutoff; beta finite-part checks PASS.')
