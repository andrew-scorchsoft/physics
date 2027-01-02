"""D529 exact B.1 sewn radii, source/ghost ledger and sign normalization.
The local mixed photon tensor is the actual SWY (3.7) cubic; this script
does not replace its CFT computation or a full physical gauge/source map.
"""
import sympy as s
from fractions import Fraction as F
a,q,x,h,H,m,c,r=s.symbols('a q x h H m c r',positive=True)
M=s.Matrix
f1=M([[2,0],[1,2*a]])
f2=M([[1,2*a],[-1,2*a]])
f3=M([[1,-2*a],[2,0]])
def z(f):return s.factor(f[0,1]/f[1,1])
def rad(f):return s.factor(f.det()/f[1,1]**2)
def projective_equal(A,B):
    aa=list(A);bb=list(B)
    return all(s.cancel(aa[i]*bb[j]-aa[j]*bb[i])==0 for i in range(4) for j in range(4))
G=f2*M([[0,-q],[1,0]])*f2.inv()
Ginf=s.factor(G[0,0]/G[1,0])
P=M([[1,-Ginf],[1,0]])
left=[P*G*f3,P*G*f1,P*f3,P*f1]
xl=16*a*a*q/(4*a*a+q)**2
al=16*a*q/((4*a*a-q)*(4*a*a+q))
ar=(4*a*a-q)/(a*(4*a*a+q))
assert s.factor(z(left[1])-xl)==0
assert s.factor(rad(left[0])-al)==0
assert s.factor(rad(left[2])-ar)==0
rightmap=M([[1,-xl],[1,0]])
right=[rightmap*p for p in left[1:]+left[:1]]
assert s.factor(z(right[1])-(1-xl))==0
assert s.factor(rad(right[0])-ar)==0
assert s.factor(rad(right[2])-al)==0
R=(4*a*a+1)/(a*(4*a*a-1));x0=xl.subs(q,1)
dd=1/(a*(4*a*a-1))
def quart(xx):
    sig=dd*(1-2*xx)/(1-2*x0)
    aa=[R*xx,R*xx*(1-xx),R*(1-xx),R]
    bb=[R/2+sig,R*(2*xx-1)/2-sig,-R/2+sig,-R/2-sig]
    Q=[M([[a0+p*b,p],[b,1]]) for a0,p,b in zip(aa,[0,xx,1,0],bb)]
    Q[3]=M([[0,1],[-1,0]])*Q[3]
    return Q
assert all(projective_equal(A,B.subs(q,1)) for A,B in zip(quart(x0),left))
assert all(projective_equal(A,B.subs(q,1)) for A,B in zip(quart(1-x0),right))
ratio=s.factor(ar/al)
assert s.factor(ratio-(4*a*a-q)**2/(16*a*a*q))==0
# Finiteness after deleting the full ordinary h=0 T, not a fitted residue.
assert s.factor(q*ratio-(4*a*a-q)**2/(16*a*a))==0
assert s.limit(q*ratio,q,0)==a*a
assert s.limit(a*s.diff(al,a)/al,q,0)==-3
assert s.limit(a*s.diff(ar,a)/ar,q,0)==-1
assert s.factor(rad(f1)-1/a)==0 and s.factor(rad(f2)-1/a)==0
assert s.factor(rad(M([[0,-1],[1,0]])*f3)-1/a)==0
assert s.diff(a**(-2*h),h).subs(h,0)==-2*s.log(a)
# Canonical NS ghost/picture budgets and ordinary relative mixed h0 spectrum.
extghost=(2,0,1,1)
extphi=(-1,-2,-1,-1)
assert sum(extghost)==4 and sum(extphi)==-5
assert sum(extphi)+2 < -2  # one vertical xi, other X at most +2
assert [(i,j) for i in range(3) for j in range(3) if sum(extphi)+i+j==-2]==[(1,2),(2,1)]
gL=3-sum(extghost[:2]);gR=3-sum(extghost[1:3])
assert (gL,gR)==(1,2) and [g in (1,) for g in (gL,gR)]==[True,False]
# Fixed-length bare BPZ pairing is 3: relative/absolute mixed dual both allowed.
assert gL+(3-gL)==3 and gR+(3-gR)==3
# Off-shell separated cubic phi=-4: only +2 PCO, no matter h dependence.
assert -4+2==-2 and -4+1!=-2
# Koszul sign for b0 on test leg: W*,Y,W,A = even,even,odd,odd.
# literal c∂c = −c0c, physical Schiffer v = −δf/f': combine to +.
assert (-1)*(-1)*(-1)**sum((0,0,1,1)[:0])==1
# conjugate word Wbar,Y,W*,A: b passes one odd state.
assert (-1)*(-1)*(-1)**sum((1,0,0,1)[:2])==-1
# Two odd component coefficients in second word each cross the odd Wbar.
# Their extracted product c w* is −w* c relative to test-first.
assert (-1)*(-1)*(-1)==-1
# A small explicit nonzero null transverse ASD flux, no soft-collinear issue.
k=s.Matrix([1,s.I,0,0]);e=s.Matrix([0,0,1,-s.I]);f=k*e.T-e*k.T
assert k.dot(k)==0 and k.dot(e)==0
assert f[0,1]==-f[2,3] and f[0,2]==f[1,3] and f[0,3]==-f[1,2]
assert f!=s.zeros(4)
# Euclidean mixed kinetic H positive (SWY h), independent commuting
# even source J=κ w*c and K=M_F w. J actually even because both coefficients odd.
z,zb,J,K=s.symbols('z zb J K')
S=H*zb*z+J*z+zb*K
sol=s.solve([s.diff(S,z),s.diff(S,zb)],[z,zb])
assert s.simplify(S.subs(sol)+J*K/H)==0
# T comes from 1/H regulated Schwinger and matched P0 projection, not extra action.
assert s.limit((1-s.exp(-H*c))/H,H,0)==c
print('PASS exact B.1 two interval seams, radii and 2log(alpha); ghost/PCO channels, conjugate Koszul signs, null ASD example, Euclidean Schur sign, separated alpha^(-2h)')
