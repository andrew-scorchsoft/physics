"""Independent arithmetic of saturated weights and long-tube/collision obstructions."""
import sympy as S
from itertools import product
from fractions import Fraction as Q
import mpmath as M
M.mp.dps=35

# Raw field exponent conversion independently computed from disk and mixed
# rescalings. Use half-integer exact math; j denotes removed triplets.
min_k={}
for ND,Wmax,pair,name in [(2,8,0,'two leading'),(2,10,0,'disk/annulus corrected'),(3,14,2,'three disk')]:
    vals=[]
    for b,d,l,m,j in product(range(15),range(15),range(9),range(9),range(5)):
        if l<m or (l-m)%2 or (b+m)%2 or b+m<pair: continue
        W=b+d+Q(3,2)*(l+m)+2*j
        if W>Wmax: continue
        p=Q(d,2)+Q(l-m,4)
        s=Q(b-l,2)-j
        j_raw=Q(b+m,2)-ND
        nu=2*j_raw+p-s
        assert nu==W/2-2*ND
        vals.append(7+s-p)
    min_k[name]=min(vals)
assert min_k=={'two leading':3,'disk/annulus corrected':2,'three disk':2}

# Explicit adverse, regular grade monomial: two pure chi^4 marks times
# chi^4 w^2 disk correction; W14, 3 disk divisors.
b,d,l,m,j,ND=2,12,0,0,0,3
p=Q(d,2); s=Q(b,2); jraw=Q(b,2)-ND
kap=7+s-p; nu=2*jraw+p-s
assert (p,s,jraw,kap,nu)==(6,1,-2,2,1)
assert kap-1>0 and kap-2==0 # additional h^1 finite; h^2 not.
assert nu+kap-2==1 # one pure classical factor; safe at target ε^-1
assert nu+kap-4==-1 # two external factors; exactly marginal

# Pure complex wave amplitudes: chiral positive instanton one-point.
norm=S.symbols('N',real=True)
NS=norm; RR=S.I*norm
U=RR-S.I*NS; V=RR+S.I*NS
assert U==0 and V==2*S.I*norm and U*V==0

# Actual identity OPE primitive in a collar with x=q(1+Bq): subtraction
# of leading and chart terms leaves nonuniform residual when d=1.
q,B=S.symbols('q B',positive=True)
for dd,expected in [(0,-B**2*q/4),(1,-S.Rational(3,2)*B**2/q)]:
    residual=-((q*(1+B*q))**(-1-2*dd))/4 + q**(-1-2*dd)/4 - (1+2*dd)*B*q**(-2*dd)/4
    assert S.simplify(S.limit(residual/expected,q,0)-1)==0

# A pair of genuinely additive mass marks (or P^2 derivatives) produces
# logarithmic E1(BL) after d=6 transverse integration at D=0.
L=M.mpf('2')
for Bv in map(M.mpf,['0.1','0.003','0.00001']):
    v=M.quad(lambda t:M.exp(-Bv*t)/t,[L,1/Bv,M.inf])
    exact=M.e1(Bv*L)
    assert M.almosteq(v,exact)
    # multiplicative log-B derivatives, in contrast, tend to zero.
    d1=M.quad(lambda t:-Bv*t*t**(-3)*M.exp(-Bv*t),[L,1/Bv,M.inf])
    d2=M.quad(lambda t:((Bv*t)**2-Bv*t)*t**(-3)*M.exp(-Bv*t),[L,1/Bv,M.inf])
    assert abs(d1)<=Bv/L
    assert abs(d2)<=Bv/L+Bv**2*exact
assert abs(M.e1(M.mpf('1e-25'))+M.euler+M.log(M.mpf('1e-25')))<M.mpf('2e-25')
print('Independent marked grade, UV pure-disk chirality, collar and long d=6 tube tests pass.')
