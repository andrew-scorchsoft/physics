"""Independent finite count of D369 saturated boundary exponents."""
from fractions import Fraction as F
from itertools import product
import sympy as S
# Check all low finite monomial counts under the true old-variable scaling.
# d,b,m,l,e,f count displacement, mixed NS, mixed/lifted odd, aux, source
rows=[0]*4
for d,b,m,l,e,f,k in product(range(9),range(7),range(9),range(9),range(3),range(3),range(-2,2)):
    wt=F(d-b)-F(m,2)+F(3*l,2)+2*e+2*f+4*k
    eta=4+2*e+2*f+4*k
    if wt==F(3,2):
        # absolute surface coefficient on chi sphere: exterior saturation
        y=7-l;r=8-m-y
        if y>=0 and r>=0 and r%2==0:
            chi_exp=5+d+r//2-4-(b+y)
            assert chi_exp==-eta
            rows[0]+=1
        # w surface: one more mixed odd, no extra lifted odd
        y=8-l;r=7-m-y
        if y>=0 and r>=0 and r%2==0:
            w_exp=3+b+y-6-d-r//2
            assert w_exp==eta
            rows[1]+=1
    if wt==2:
        y=8-l;r=8-m-y
        if y>=0 and r>=0 and r%2==0:
            assert 6+d+r//2-4-(b+y)==-eta
            assert 4+b+y-6-d-r//2==eta
            rows[2]+=1
    if wt==2 and not b and not m and k==-1 and e==1:
        # Example P with safe counts but H replacing D by a lifted odd
        # member shifts e->0 and l->l+1.
        t_wt=F(d)-F(m,2)+F(3*(l+1),2)+2*(e-1)+2*f+4*k
        assert t_wt==F(3,2)
        if f==0: assert eta==2 and eta-2==0
        rows[3]+=1
print("Checked chi, w, body and auxiliary-homotopy counts:",rows)
# Independent two-plane absolute moment normalisation from polar coordinates.
p,a=S.symbols('p a', positive=True)
R=S.symbols('R',positive=True)
for q in (0,1,2,3,4,5):
    v=S.integrate(R**(2-S.Rational(q,2))*S.exp(-a*R**2),(R,0,S.oo))
    v0=S.integrate(R**2*S.exp(-a*R**2),(R,0,S.oo))
    assert S.simplify(v/v0-a**S.Rational(q,4)*S.gamma((3-S.Rational(q,2))/2)/S.gamma(S.Rational(3,2)))==0
print("Absolute phi radial moment formula passes for degrees 0..5.")
