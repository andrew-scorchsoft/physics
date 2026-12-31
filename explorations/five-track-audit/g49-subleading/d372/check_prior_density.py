"""D372: exact fixed-collar spectral integrals and nonuniform fraction log."""
from math import exp, log, pi
from scipy.integrate import quad
from scipy.special import exp1
import sympy as s

m,L=s.symbols('m L',positive=True)
assert s.integrate(s.exp(-m*s.Symbol('x',positive=True)),(s.Symbol('x',positive=True),L,s.oo))==s.exp(-L*m)/m
assert s.series((1-s.exp(-m*L))/m,m,0,4).removeO()==L-L**2*m/2+L**3*m**2/6-L**4*m**3/24
x,d=s.symbols('x d',positive=True)
A=s.integrate((1-x)**(-2),(x,d,1-d))
assert s.simplify(A-(1/d-1/(1-d)))==0
assert s.integrate(x**(-2),(x,L,s.oo))==1/L

# Strip coordinates s_mixed=x*T, t_ordinary=(1-x)*T.
# Omit common 1/(16*pi*pi) in quadratures to improve numerical accuracy.
def rectangle(m,L):
    return exp(-m*L)/(m*L)
def middle(m,L,delta):
    return quad(lambda x:exp1(m*x*max(L/x,L/(1-x)))/(1-x)**2,
                delta, 0.5, epsabs=1e-10)[0]+quad(
                lambda x:exp1(m*x*max(L/x,L/(1-x)))/(1-x)**2,
                0.5,1-delta,epsabs=1e-10)[0]
# Compute the two complementary end wedges independently, not by subtraction.
# x<delta: s<k*t. Integrate s first with t>=L/k.
# x>1-delta: t<k*s. Integrate t first with s>=L/k.
def ends(m,L,delta):
    k=delta/(1-delta)
    lo=quad(lambda t:(exp(-m*L)-exp(-m*k*t))/(m*t*t),L/k,float('inf'),epsabs=1e-8)[0]
    # for m>0 finite, use exp1 for the second 1/s integral
    hi=exp(-m*L/k)/(m*L)-exp1(m*L/k)/k
    return lo+hi
for delta in [0.125,0.2,0.35]:
    for mval in [0.02,0.005,0.001]:
        got=middle(mval,1.,delta)+ends(mval,1.,delta)
        assert abs(got-rectangle(mval,1.))<1e-7*rectangle(mval,1.)
    # Constant drops out of a finite difference in log m.
    slope=(middle(1e-8,1.,delta)-middle(1e-7,1.,delta))/log(10)
    assert abs(slope-(1/delta-1/(1-delta)))<1e-5

# Actual leading scalar sewn residue dressing h/(h±J), with its mixed strip
# removed. First-order flux derivatives at fixed h inside |J|<h only.
h,J=s.symbols('h J',positive=True)
for sign in [-1,1]:
    M=h+sign*J
    pole=h*s.exp(-L*M)/M
    cap=h*(1-s.exp(-L*M))/M
    assert s.simplify(pole+cap-h/M)==0
    # At fixed positive |J|/h<1, h~sqrt(g). The short mixed cap starts at h L.
    u,v,t=s.symbols('u v t')
    assert s.series(cap.subs({h:t*u,J:t*v}),t,0,2).removeO().simplify()==L*t*u
print('PASS: two independent Schwinger lengths; spurious fraction-fixed log and endpoint cancellation; physical scalar mixed-pole subtraction.')
