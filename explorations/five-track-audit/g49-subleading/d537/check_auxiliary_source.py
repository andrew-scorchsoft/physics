"""D537 literal C tester, exact mixed cubic endpoints and free source packet.
Actual D508 vector density is an independently calculated input; no physical gauge-period assumption.
"""
from itertools import permutations
import sympy as S
# Small-Hilbert normalized ghost correlator, no extra explicit xi_ref moved
# across only one of the two amplitudes. Group labels: bc=0, eta-xi=1,
# odd phi=2, matter=3. b at end raw residue with external c_t.
hor=[('c0',0),('eta0',1),('Et',2),('Ht',3),('cR',0),('ER',2),('HR',3),('cp',0),('xip',1)]
ver=[('c0',0),('eta0',1),('ct',0),('Et',2),('Ht',3),('cR',0),('ER',2),('HR',3),('xip',1)]
vec=[('c0',0),('c0p',0),('E0',2),('psi0',3),('Et',2),('Ht',3),('cR',0),('ER',2),('HR',3),('Ep',2),('G',3)]
def inv(seq):return sum(a[1]>b[1] for i,a in enumerate(seq) for b in seq[i+1:])
assert inv(hor)==13 and inv(ver)==9
# G-first matter order requires moving G across three odd matter insertions.
assert inv(vec)+3==13
# Explicit ξref before the list is moved across exactly three bc c's in
# every attached branch. It flips all signs, not one of the testers only.
for l in (hor,ver,vec):assert sum(a[1]==0 for a in l)==3
# Ordinary b at end, remove c_t with seven intervening odd factors:
assert (-1)**7*(-1)==1
# finite bc and pair factors before R→∞; order of W spin B∞ is Wbar first.
t,p,R,Binf=S.symbols('t p R Binf',nonzero=True)
vand=lambda L:S.prod(a-b for i,a in enumerate(L) for b in L[i+1:])
eta=1/p**2;phi=1/(t-R);matter=Binf/R
hc=S.factor(S.limit((-1)**inv(hor)*vand([0,R,p])*eta*phi*matter/4,R,S.oo))
# physical Schiffer− and Y component extraction− multiply to + for hc.
assert hc==Binf/(4*p)
# vertical PCO −d p∂ξ, Y component extraction−; no b.
vc=S.factor(S.limit((-1)**inv(ver)*vand([0,t,R])*eta*phi*matter/4,R,S.oo))
assert vc==-Binf*t/(4*p**2)
# direct fused result C = +B∞/4 L^h d(t/p).
assert S.factor(hc-Binf*S.diff(t/p,t)/4)==0 and S.factor(vc-Binf*S.diff(t/p,p)/4)==0
# Both cubic maps in attached chart, tail parameter r=q/(4alpha²).
r,v,alpha,h=S.symbols('r v alpha h', positive=True)
tL=4*r/(1+r)**2;tR=1-tL
pL=4*r/((1+r)*(1+r-(1-r)*v));pR=S.factor((pL-tL)/pL)
assert S.factor(pR-v*(1-r)/(1+r))==0
orb=[-1,S.Rational(1,2),2]
FL=S.factor(sum((tL/pL).subs(v,x) for x in orb)/3);FR=S.factor(sum((tR/pR).subs(v,x) for x in orb)/3)
assert FL==(1+3*r)/(2*(1+r)) or S.factor(FL-(1+3*r)/(2*(1+r)))==0
assert S.factor(FR-(1-r)/(2*(1+r)))==0
assert S.limit(FL,r,0)==S.limit(FR,r,0)==S.Rational(1,2)
L=(1+r)/(4*alpha*(1-r));dlog=S.diff(L,r)/L
# D508 attached vector one-form F=(1−2t/p)dlog L. Compact L constant.
F_att=S.factor(((1-2*FL)-(1-2*FR))*dlog)
assert S.factor(F_att+8*r/((1-r)*(1+r)**2))==0
# Integrate C by parts across compact+tail+vertical joins; common endpoints.
C_att_density=S.factor(-h*(FL-FR)*dlog)
assert S.factor(C_att_density-h*F_att/2)==0
# Literal free packet on pure D3 canonical level, k² relation.
k=S.symbols('k0:4');H=2*sum(x*x for x in k)
Q=S.zeros(12);b0=S.zeros(12);Y,B,C,D=0,1,6,11
Q[B,Y]=-H;Q[C,B]=-S.Rational(1,2);Q[D,C]=-H
for j,kj in enumerate(k):
 i=2+j; ii=7+j
 Q[i,Y]=kj;Q[ii,i]=-H;Q[C,i]=-kj;Q[ii,B]=-kj;Q[D,ii]=kj;b0[i,ii]=-1
b0[Y,B]=-1;b0[C,D]=-1
assert (Q*Q).applyfunc(S.simplify)==S.zeros(12)
assert (Q*b0+b0*Q-H*S.eye(12)).applyfunc(S.simplify)==S.zeros(12)
T=S.zeros(12,1);T[C]=1
for j,kj in enumerate(k):T[7+j]=2*kj
assert T==-2*Q[:,B]
# NN-outside B3 ghost cube at B3=0, Wbar=1,W=infty.
# Relative sign of its common ordered spin-pair factor irrelevant to zero.
a1,d,b=sA,sd,sb=S.symbols('a1 d b',nonzero=True)
# Split +2 X, bc finite 1/[B²(1−B)], φ −d⁴(d−1)², eta∂ξ=1/A².
Split=-d**4*(d-1)**2/(b*b*(1-b)*a1*a1)
Cube=S.factor(-S.Rational(1,4)*(2*S.diff(Split,a1)+S.diff(Split,d)+S.diff(Split,b)).subs({a1:p,d:p,b:p}))
assert S.factor(Cube-(1-2/p)/4)==0
assert sum(Cube.subs(p,x) for x in orb)==0
# Mixed b0-less endpoint ghost census; external sums for C/W and Y/W.
# If C/W ordinary, requires gh0(absent); if vertical, gh1 exists but PCO
# cloud unchanged. Moving Y/W component therefore cannot leave finite boundary.
assert 3-(2+1)==0 and 4-(2+1)==1
assert 3-(1+0)==2 and 3-(1+1)==1 # Y/W absolute dual, B/W physical
# Exact relative amplitude and common BPZ inverse. Vector raw in D508
# I_U=−k B∞ F/8; auxiliary direct form integrated gives +h B∞ F/8.
F=S.symbols('F');IU=S.Matrix([-x*Binf*F/8 for x in k]);IC=H*Binf*F/8
assert S.expand(IC+2*(S.Matrix([k])*IU)[0])==0
# Both testers even, same component extraction; D489 BPZ relative opposite.
N=S.symbols('N',nonzero=True);sU=-IU/N;sB=-IC/(-N)
assert S.expand(sB-2*(S.Matrix([k])*sU)[0])==0
lam=Binf*F/(8*N)*-1
assert (sU+S.Matrix(k)*lam).applyfunc(S.simplify)==S.zeros(4,1)
assert S.simplify(sB+H*lam)==0
print('PASS same no-ref C/vertical sign, actual B.1 tail means and finite companion, literal free Q packet, exact b0less B cube zero and opposite BPZ output')
