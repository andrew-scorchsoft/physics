"""Independent endpoint margins, product-current extension and odd Jacobian toy."""
from itertools import product
from fractions import Fraction as Q
from math import factorial, exp
import sympy as s

# Separate product factors, allow both factors to carry odd legs; enforce
# saturation on the PRODUCT, not prematurely on each.
def cand(B, min_bcc, kind=None):
    for w,c,m,l,x,j in product(range(B//2+1),range(B//2+1),
                                 range(B//3+1),range(B//3+1),
                                 range(B//4+1),range(B//4+1)):
        if 2*(w+c)+3*(m+l)+4*(x+j)>B or (w+m)%2 or w+m<min_bcc: continue
        if kind=='r' and w==0 or kind=='h' and c==0: continue
        yield w,c,m,l,x,j

for n in (0,2,4):
    for kind in ('r','h'):
        for shape,factors in [('single', [list(cand(8,0,kind)),[(0,)*6]]),
           ('leading times mixed disk',[list(cand(4,0,kind)),list(cand(12,2))]),
           ('leading times annulus',[list(cand(4,0,kind)),list(cand(4,0))])]:
            vals=[]
            for v,u in product(*factors):
                w,c,m,l,x,j=(a+b for a,b in zip(v,u))
                if j>n or l<m or (l-m)%2: continue
                B=2*(w+c)+3*(m+l)+4*(x+j)
                a=Q(w-l,2)-j
                b=Q(c,2)+Q(l-m,4)
                assert a-b==w+m+x-Q(B,4)
                assert b>-3 and n+5+a>-1
                if kind=='r':
                    margin=n+2+a-b
                    assert margin>=n+2
                else:
                    margin=min(b+2,n+4+a-b)
                    assert margin>=min(Q(5,2),n+2)
                vals.append(margin)
            assert vals
            print(n,kind,shape,len(vals),min(vals))

# Odd change of coordinates from multilinearity of top wedge:
M=s.Matrix([[i+j+1 if j>=i else (1 if i==j+1 else 0)
             for j in range(4)] for i in range(4)])
assert M.det()!=0
assert (M.inv().T).det()==s.Rational(1,M.det())
print('odd orbit coefficient',M.det(),(M.inv().T).det())

# Boundary example: gamma(5,u) primitive and its variation.
u=s.symbols('u',positive=True)
gamma5=24*(1-s.exp(-u)*sum(u**k/s.factorial(k) for k in range(5)))
assert s.diff(gamma5,u).expand()==u**4*s.exp(-u)
assert s.simplify(gamma5.subs(u,1)-(24-65/s.E))==0
TV=2*5**5/s.E**5
assert TV==6250*s.exp(-5)
print('corner',gamma5.subs(u,1),TV)

# A shared connected pair source: radial generating coefficients divide by
# the leading row AND its mean r.
n=s.symbols('n', integer=True, nonnegative=True)
y=-6+6/(n+1)+2*n*(2*n+1)/(n+1)
assert s.factor(y)==4*n*(n-1)/(n+1)
assert [y.subs(n,i) for i in range(3)]==[0,0,s.Rational(8,3)]
assert 3*(y.subs(n,2)-2*y.subs(n,1)+y.subs(n,0))==8
assert 3*y.subs(n,2)-4*y.subs(n,1)+y.subs(n,0)==8
print('connected pair: p2=4, L=8')

# If the extra factor is instead an allowed-by-grade pure DD chi^6
# polynomial (NOT asserted as actual string vertex), the leading flow has
# precisely marginal protected-row endpoints. Translation/source Ward needed.
# r flow r times chi^6 -> a=1,b=3; h flow chi^2 times chi^6 -> a=0,b=4.
assert 0+2+1-3==0 and 0+4+0-4==0
print('pure DD conditional failure modes at n=0')
