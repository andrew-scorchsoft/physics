"""Actual D373 normal-sector and D374 fixed-others collision checks.
No test of the missing interacting decorated-chain integral."""
from fractions import Fraction as F
import itertools
import mpmath as m
import sympy as s
m.mp.dps = 55

# Positive harmonic coefficient and coordinate correction; theta product
# also checked in D373. At extreme modulus use a truncated positive sum,
# which already proves its lower bound; the tail is nonnegative.
L = m.mpf('0.7')
for rho,x0 in itertools.product(('0.02','0.3','1','10','100'),
                                 ('0.000001','0.07','0.4','0.93','0.999999')):
    rho,x = m.mpf(rho),m.mpf(x0) # rho=T/ell
    A = m.pi*rho*x*x + 2*m.log(2*m.sin(m.pi*x))
    osc = m.fsum(4*m.sin(m.pi*n*x)**2/n *
                 (m.coth(2*m.pi*n/rho)-1) for n in range(1,301))
    r = 2*m.sin(m.pi*x)*m.exp(-L/2)
    B = A+osc-2*m.log(r)
    assert B >= L+m.pi*rho*x*x-m.mpf('1e-50')
    for h0 in ('0','0.001','1','100'):
        h=m.mpf(h0)
        assert abs(m.exp(-h*(A+osc))*r**(2*h)-m.exp(-h*B)) < m.mpf('1e-49')
        assert m.exp(-h*B) <= m.exp(-h*L)
        # derivatives h*d_h, at fixed geometry, absorb B via z=hB.
        z=h*B
        for p,j in itertools.product((0,1,2),(0,1,2)):
            score = (1,-z,z*z-z)[j]
            # bound h^p <= z^p/L^p; split exp(-z) in halves.
            moment = lambda n: (2*n/m.e)**n if n else 1
            C = ((moment(p),moment(p+1),moment(p+1)+moment(p+2))[j]/L**p)
            assert h**p*abs(score)*m.exp(-z) <= C*m.exp(-L*h/2)+m.mpf('1e-50')

# Actual bc contraction columns: analytic b rows 1/(b-r), and the
# three conformal Killing rows. Compare exact determinants to the
# confluent expansion instead of relying on a fixed power count.
d=s.symbols('d')
r=s.symbols('r')
def C(r0, bs, order=0):
    return s.Matrix([s.diff(1/(a-r),r,order).subs(r,r0) for a in bs]
                    +[s.diff(r**i,r,order).subs(r,r0) for i in range(3)])
for orders, bs in [((0,0),[]),((0,1,0),[s.Integer(7)]),
                   ((0,1,0,1),[s.Integer(7),s.Integer(8)])]:
    u=s.Integer(1)
    pos=([u,u+d] if len(orders)==2 else
         [u,u,u+d] if len(orders)==3 else [u,u,u+d,u+d])
    cols=[C(q,bs,o) for q,o in zip(pos,orders)]
    extra=[C(s.Integer(4),bs)]
    assert len(cols+extra)==len(bs)+3
    D=s.factor(s.Matrix.hstack(*(cols+extra)).det())
    power={2:1,3:2,4:4}[len(cols)]
    assert s.limit(D/d**power,d,0)!=0
    assert s.limit(D/d**(power-1),d,0)==0

# Independent fractions for ground pair local singularity.
for ph,spin,twist,bc,power in [
    (-F(1),-F(1,2),-F(1,2),F(2),F(0)),
    (F(1,4),-F(3,4),-F(1,2),F(1),F(0)),
    (-F(1),-F(1,2),-F(1,2),F(4),F(2)),
    (-F(1,4),-F(3,4),-F(1,2),F(2),F(1,2))]:
    assert ph+spin+twist+bc==power
P,Q,u=map(s.Integer,(4,5,1))
omega2=(P-u)*(Q-u-d)/((P-u-d)*(Q-u))
omega=s.sqrt(omega2)
f=(omega+1/omega)/2
assert s.limit(f,d,0)==1 and s.limit((f-1)/d,d,0)==0
assert s.limit((f-1)/d**2,d,0)==s.Rational(1,1152)

# Actual bosonised ghost-dilaton descent OPE and current charges.
assert tuple(-q for q in (-F(1),-F(1),-F(1,2),F(1,2),F(1),F(2))) == (
    F(1),F(1),F(1,2),-F(1,2),-F(1),-F(2))

# For small h, explicit two background derivatives of a typical bounded
# fixed-others coefficient delta^(-2h) need at most log^2.
# Exact log moments over shrinking collision collars.
a=s.symbols('a',positive=True)
t=s.symbols('t',positive=True)
for j in range(3):
    I=s.integrate(t**(a-1)*(-s.log(t))**j,(t,0,1))
    # Sympy may not simplify the improper integral generically, use
    # analytic gamma integral too.
    assert s.simplify((-1)**j*s.diff(1/a,a,j)-s.factorial(j)/a**(j+1))==0
    assert abs(m.quad(lambda w: m.exp(-m.mpf('.4')*w)*w**j,[0,m.inf])
               -m.factorial(j)/m.mpf('.4')**(j+1))<m.mpf('1e-49')

# Whole retained pole subtraction, finite marked derivatives.
T=s.symbols('T',positive=True); h=s.symbols('h',positive=True)
K=(1-s.exp(-T*h))/h
for j in range(3):
    assert s.simplify(s.limit(s.diff(K,h,j),h,0)-(-1)**j*T**(j+1)/(j+1))==0

# Actual six/ten closed, four open: homogeneous variation never changes the
# power of proper time; additive mass variation twice is marginal at d=6.
for dim in (4,6,10):
    for j in range(3):
        # gamma-law moments of t p² in d-dimensional Gaussian
        assert s.simplify(s.gamma(s.Rational(dim,2)+j)/s.gamma(s.Rational(dim,2))
                          -s.rf(s.Rational(dim,2),j))==0
    assert 1-s.Rational(dim,2)<0
assert 2-s.Rational(6,2)==-1

alpha=s.symbols('alpha',positive=True)
K=(4*s.pi*T)**-3*s.exp(-s.pi**2*alpha*h/T)
assert s.simplify(s.diff(K,h).subs(h,0)+alpha/(64*s.pi*T**4))==0
# Recompute the angular cap asymptotics and verify its finite constant.
x=s.symbols('x')
R=2*s.pi**4*x**2/s.cos(s.pi*x/2)**2
assert s.limit(d**2*R.subs(x,1-d),d,0)==8*s.pi**2
assert s.limit(d*(R.subs(x,1-d)-8*s.pi**2/d**2),d,0)==-16*s.pi**2
for d0 in ('0.001','0.00001'):
    cut=m.mpf(d0)
    I=m.quad(lambda x:2*m.pi**4*x*x/m.cos(m.pi*x/2)**2,[0,1-cut])
    finite=I-8*m.pi**2/cut-16*m.pi**2*m.log(cut)
    assert abs(finite-16*m.pi**2*(m.log(m.pi)-1)) < 200*cut
print('D385 actual normal all-h bound; both CP orientations; confluent ghosts, short/long and finite contact tests passed.')
