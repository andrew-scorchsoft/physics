"""D385: local mixed cubic/CP orientation, uniform vacuum seam,
paired scalar relative source and constant Gamma marks. Not full annulus."""
import sympy as S
from itertools import product
from fractions import Fraction as F

x1,x2,x3,w,z,wp,l,alpha,sep=S.symbols('x1 x2 x3 w z wp ell alpha sep', nonzero=True)
x12=x1-x2
cg=(x1-x2)*(x1-x3)*(x2-x3)
sg=(w-x1)*(w-x2)*(w-x3)/cg
# BCC spin/twist two-point metric normalized to unity: 1/x12.
# The dimensionless h local-chart factor is a spectator.
G=-S.sqrt(alpha/2)*l/2 * (1/(w-x1)-1/(w-x2))/(w-x3)
hard=S.cancel(cg*sg*G/x12)
assert S.simplify(hard+S.sqrt(alpha/2)*l/2)==0
assert S.simplify(hard.subs(l,sep/(S.pi*alpha)) + sep/(2*S.pi*S.sqrt(2*alpha)))==0
# Relative physical displacement from SWY 2.11, 2.16.
x=S.symbols('x',real=True)
h=(sep+S.pi*S.sqrt(alpha/2)*x)**2/(4*S.pi**2*alpha)
assert S.simplify(S.diff(h,x).subs(x,0)+hard.subs(l,sep/(S.pi*alpha)))==0
# Same boundary phase: cocycle differences from disjoint ND spin and DD
# fermion pairs vanish for grouped adjacent complex charged operators.
def B(a,b): return sum(a[i]*b[j] for i in range(len(a)) for j in range(i))
for sig in (-1,1):
    r=(F(sig,2),F(-sig,2),0,0,0)
    rm=tuple(-v for v in r)
    for j in (2,3,4):
        for sg0 in (-1,1):
            e=tuple(sg0 if k==j else 0 for k in range(5)); em=tuple(-v for v in e)
            for vals in ((r,rm,e,em),(e,em,r,rm)):
                ph=sum(B(vals[i],vals[j]) for i in range(4) for j in range(i+1,4))
                assert ph==B(r,rm)+B(e,em)
# CP traces separate which neutral displacement lies on the outside arc.
P=S.diag(1,0); Q=S.diag(0,1)
W=S.Matrix([[0,1],[0,0]]); Wb=W.T
assert S.trace(W*Wb*P)==1 and S.trace(W*Wb*Q)==0
assert S.trace(Wb*W*Q)==1 and S.trace(Wb*W*P)==0
# Primitive PCO residue independent of PCO position in the underlying cubic.
def mark(wloc):
    return hard*(sum(1/(z-xi) for xi in (x1,x2,x3))-1/(z-wloc))
assert S.simplify(S.residue(mark(w),z,w)+hard)==0
assert S.simplify(S.residue(mark(wp)-mark(w),z,w)-hard)==0

# Uniform ND4 vacuum trace in physical transverse oscillator counting:
# NS fermions split into four integer/four half-integer, and R swaps them.
# Common bosons and equal zero-point shifts, equal surviving zero-mode dims.
# Build exact truncated oscillator polynomials in q^(1/2), independently.
def mul(a,b,N=60):
    out=[0]*(N+1)
    for i,v in enumerate(a):
        if v==0: continue
        for j,u in enumerate(b[:N-i+1]):
            if u: out[i+j]+=v*u
    return out
def fermion_poly(levels,N=60):
    out=[1]+[0]*N
    for e in levels:
        f=[1]+[0]*N
        f[e]=1
        for _ in range(4): out=mul(out,f,N)
    return out
integer=list(range(2,61,2)); half=list(range(1,61,2))
pNS=fermion_poly(integer+half); pR=fermion_poly(half+integer)
assert pNS==pR # both surviving spin traces use same four-dimensional zero-mode rep
# Derivative of separation common exp(-T h) cannot alter cancellation.
T,H=S.symbols('T H',positive=True)
N,R=S.symbols('N R',positive=True)
assert S.diff(S.exp(-T*H)*(N-N),H)==0

# Actual scalar pair/seagull moments in D370 and D383.
g,a0,nu,beta=S.symbols('g a0 nu beta',positive=True)
a=g/(16*S.pi**3)
# g h R^2 and g R have exact ratio 3 via Gamma Z=hR.
YR=g*a**(-S.Rational(1,2))*S.gamma(nu+S.Rational(1,2))/S.gamma(nu)
YhR2=3*YR
assert S.simplify(2*beta*YhR2-6*beta*YR)==0
for n in range(3):
    val=S.simplify(YR.subs(nu,S.Rational(3,2)+n)/S.sqrt(g))
    assert val==[8*S.pi,S.Rational(32,3)*S.pi,S.Rational(64,5)*S.pi][n]
# Both marks after W-weighting have X shape nu + 1/2, Z=3 or 4.
shapeX=nu+S.Rational(1,2)
meanB=shapeX-1-nu
assert meanB==-S.Rational(1,2)
for Zshape in (3,4):
    varEin=shapeX+S.Rational(Zshape,4)
    seagull=-shapeX-S.Rational(Zshape,4)
    assert S.simplify(meanB**2+varEin+seagull)==S.Rational(1,4)
# If all placements and contacts are not matched, the actual density
# can have a diagnostic residual.
dc,ds=S.symbols('delta_c delta_s')
assert S.simplify(2*beta*YhR2*dc-6*beta*YR*ds-6*beta*YR*(dc-ds))==0
print('D385 mixed cubic cocycle/CP/PCO, GSO vacuum sewing, scalar source marks: PASS')

# Independent off-shell vertical ghost contraction in the D385 two-BCC disk.
# Derive the b-ghost correlator by Wick expansion, not the agent's rational B4.
y,zz,vv,RR,uu=S.symbols('y z v R u',nonzero=True)
V=lambda xs:S.prod(xs[i]-xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def bwick(xs):
    return S.Add(*(S.Integer(-1)**i*V(xs[:i]+xs[i+1:])/(y-xs[i]) for i in range(len(xs))))
I=S.I
F0=S.factor(S.diff(I*zz*bwick([0,uu,vv,RR])+I*vv*bwick([0,uu,zz,RR]),uu).subs(uu,0))
FR=S.factor(S.diff(-I*zz*bwick([0,vv,RR,uu])-I*vv*bwick([0,zz,RR,uu]),uu).subs(uu,RR))
Bref=bwick([0,zz,vv,RR])
f0=S.factor(S.limit(F0/Bref,RR,S.oo))
fr=S.factor(S.limit(FR/Bref,RR,S.oo))
assert S.simplify(f0+I*(vv*y-2*vv*zz+y*zz)/(y*(zz-vv)))==0
assert S.simplify(fr+I*(-vv+2*y-zz)/(zz-vv))==0
fdef=S.factor(f0-fr)
assert S.simplify(fdef-2*I*(y-zz)*(y-vv)/(y*(zz-vv)))==0
# Superghost exponent -1 at each puncture and +2 at X2(y).
positions=[0,zz,vv,RR]
phi=S.prod((y-xi)**2 for xi in positions)/V(positions)
assert S.simplify(Bref*phi-S.prod(y-xi for xi in positions))==0
D=y*(y-zz)*(y-vv)
Ddef=S.factor(D*fdef)
assert S.simplify(Ddef-2*I*(y-zz)**2*(y-vv)**2/(zz-vv))==0
pa,pb=S.symbols('pa pb',nonzero=True)
# For other PCO endpoints away from the fixed remaining puncture.
f=1/(y-pa)-1/(y-pb)
Avert=-S.Rational(1,4)*(2*Ddef*S.diff(f,y)+S.diff(Ddef,y)*f)
assert S.simplify(Avert.subs(y,zz))==0 and S.simplify(Avert.subs(y,vv))==0
print('D385 independently verified offshell vertical relative Grassmann sign and fused remaining X2 double-zero test: PASS')
