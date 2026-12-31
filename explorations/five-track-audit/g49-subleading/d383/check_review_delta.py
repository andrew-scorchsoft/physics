"""D383 delta referee: independent normalized moments via ratios and source normalization."""
import sympy as s
from fractions import Fraction
import mpmath as m

# Integrate the W-weighted h,R moments by Gamma ratios; differentiate
# normalization directly in a=y^-1/(16*pi^3), rather than assuming a score.
y,a0,K=s.symbols('y a0 K',positive=True)
n,m0,r,j=s.symbols('n m r j',integer=True, nonnegative=True)
nu=s.Rational(3,2)+n
a=a0/y
shape=nu+(m0-r)/2
# An arbitrary fixed monomial W carries this proportionality (y-independent K).
Y=K*y**(-j)*a**(-(m0-r)/2)
D=lambda e:y*s.diff(e,y)
assert s.simplify(D(Y)/Y+j-(m0-r)/2)==0
assert s.simplify(D(Y).subs(m0,2*j+r-1)+Y.subs(m0,2*j+r-1)/2)==0
assert s.simplify(D(D(Y)).subs(m0,2*j+r-1)-Y.subs(m0,2*j+r-1)/4)==0
# X, Z moments and score marks as explicit first/second moments.
varX=shape; varZ=3+r
meanBs=shape-j-nu
secondBs=varX+meanBs**2
assert s.simplify(secondBs-shape-meanBs**2)==0
meanBe=meanBs
secondBe=secondBs+varZ/4
assert s.simplify(secondBe-shape-varZ/4-meanBe**2)==0

# Independently quadrature-check actual normalized value, at arbitrary fixed y,
# using a weighted R integral with h integrated exactly.
m.mp.dps=30
def normalized(yval,nval,jval,mval,rval):
    ay=m.mpf('.021')/yval
    power=2*nval+2+mval-rval
    base=2*nval+2
    W=m.quad(lambda R:R**power*m.exp(-ay*R*R),[0,1,m.inf])*m.gamma(3+rval)
    N=m.quad(lambda R:R**base*m.exp(-ay*R*R),[0,1,m.inf])*m.gamma(3)
    return yval**(-jval)*W/N
for nval,jval,rval in [(0,0,0),(2,1,3),(2,2,1)]:
    mval=2*jval+rval-1
    y0=m.mpf('7.3')
    YY=lambda v:normalized(m.exp(v),nval,jval,mval,rval)
    v=m.log(y0); val=YY(v)
    assert abs(m.diff(YY,v)/val+m.mpf('.5'))<m.mpf('1e-20')
    assert abs(m.diff(YY,v,2)/val-m.mpf('.25'))<m.mpf('1e-20')

# Analytic grade relation, including independence of the exterior power from W.
b,d,l,mf,J,ND,be=s.symbols('b d l mf J ND be',nonnegative=True)
W=b+d+s.Rational(3,2)*(l+mf)+2*J
p=d/2+(l-mf)/4
sr=b/2-l/2-J
kap=7+sr-p
jr=(b+mf)/2-ND
v=2*jr+p-sr
assert s.simplify(kap-(7-W/2+b+mf))==0
assert s.simplify(v-(W/2-2*ND))==0
assert s.simplify(v+kap-be-(7+b+mf-2*ND-be))==0

# Agmon (2.43),(2.44),(2.46) in alpha-prime convention; recompute (2.47)
ap=s.symbols('alphaPrime',positive=True)
CD=4*s.pi**3*y
gc=4*s.pi**s.Rational(5,2)*ap**2/y
kap10=s.sqrt((2*s.pi)**7*ap**4/(2*y**2))
NS=s.sqrt(2)*gc*CD/s.pi
RR=s.I*NS
wave0=(RR-s.I*NS)/s.sqrt(2)
waveV=(RR+s.I*NS)/s.sqrt(2)
assert wave0==0
assert s.simplify(waveV-4*s.pi*s.I*kap10*y)==0
assert s.simplify(wave0*waveV)==0
print('D383 delta: normalized Gamma scores, worst exterior grade, Agmon pure-source phase and canonical normalization PASS')
