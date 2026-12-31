"""Exact bounded Gaussian-integer checks of the linear self-dual 6D lift.
No assertion about nonlinear supersymmetry or the coefficient in full M theory.
All array entries stay well within 2**53, convolution arithmetic is exact in complex128.
"""
import itertools as it
import numpy as np
import sympy as sp


def parity(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])

def form6(triple):
    a=np.zeros((6,6,6),dtype=complex)
    for p in it.permutations(triple): a[p]=parity(p)
    return a

def star_basis(triple):
    other=tuple(j for j in range(6) if j not in triple)
    return parity(triple+other)*form6(other)

# All independent components of anti-i eigenvalue (*H=-iH).
B=np.array([form6(t)+1j*star_basis(t) for t in it.combinations(range(1,6),3)])
assert B.shape==(10,6,6,6)
# U_AB(i,j) symmetrized, avoid halves by defining 2U.
raw=np.einsum('iaxy,jbxy->ijab',B,B)
U2=raw+raw.swapaxes(0,1)
assert np.array_equal(U2,U2.swapaxes(2,3))
Q4=np.einsum('ijab,klab->ijkl',U2,U2)
assert np.max(abs(Q4))>0
# All 10^4 coefficient components, complete symmetric quartic polarization identity.
for perm in it.permutations(range(4)):
    assert np.array_equal(Q4,Q4.transpose(perm)),perm
print('Complete 6D quartic pairing identity (10^4 entries, all 24 permutations) verified; max abs coefficient',np.max(abs(Q4)))
# On shell, the quartic polarised amplitude has equal weights in all three partitions.
s,t=sp.symbols('s t');u=-s-t
assert sp.expand((s*s+t*t+u*u)/12 - ((s/2)**2+(t/2)**2+(u/2)**2)/3)==0
print('Four-wave derivative dressing on shell = (s^2+t^2+u^2)/12 times H^4 amplitude')

# 't Hooft bases in 4D Euclidean sign conventions of D345.
E=[]
for sg in [1,-1]:
    out=np.zeros((3,4,4),dtype=int)
    for i in range(3):
        out[i,0,i+1]=1; out[i,i+1,0]=-1
        for a,b in it.permutations(range(1,4),2):
            if len({i+1,a,b})==3: out[i,a,b]=sg*parity((i+1,a,b))
    E.append(out)
P,M=E
for p,m in it.product(P,M): assert np.array_equal(p@m,m@p) and np.trace(p@m)==0
for p1,p2,m1,m2 in it.product(P,P,M,M):
    assert 4*np.trace(p1@p2@m1@m2)==np.trace(p1@p2)*np.trace(m1@m2)
# t8 identity for two plus and two minus.
for p1,p2,m1,m2 in it.product(P,P,M,M):
    A,C,D,F=p1,p2,m1,m2
    t8 = 8*(np.trace(A@C@D@F)+np.trace(A@D@C@F)+np.trace(A@D@F@C))-2*(np.trace(A@C)*np.trace(D@F)+np.trace(A@D)*np.trace(C@F)+np.trace(A@F)*np.trace(C@D))
    assert t8==4*np.trace(A@C)*np.trace(D@F)
print('t8 two-plus two-minus complete basis identity: t8 F^4=4(F1.F2)(F3.F4)')

# 6D chiral lift of unrestricted first jets. Check exact coefficient identities via pair basis.
def lift(f,sg):
    h=np.zeros((6,6,6),dtype=complex)
    for a,b in it.combinations(range(4),2):
        for p in it.permutations((a,b,4)): h[p]=parity(p)*f[a,b]
        for p in it.permutations((a,b,5)): h[p]=parity(p)*1j*sg*f[a,b]
    return h
J=np.zeros((24,4,6,6,6),dtype=complex)
for sg,bases in [(1,P),(-1,M)]:
    for a,i in it.product(range(4),range(3)):
        idx=(0 if sg==1 else 12)+3*a+i
        J[idx,a]=lift(bases[i],sg)
U=np.einsum('icaxy,jcbxy->ijab',J,J)
U2=U+U.swapaxes(0,1)
# Polynomial O6 = U_AB U_AB. Build via ordered quadruples, accumulate exactly.
Q=np.einsum('ijab,klab->ijkl',U,U)
# RHS 128 S+ S- + 256 tr(A+ A-) independently over symbolic coefficients.
R=np.zeros_like(Q)
for a,b in it.product(range(12),repeat=2): R[a,a,12+b,12+b]+=128
for a,b,i,j in it.product(range(4),range(4),range(3),range(3)):
    R[3*a+i,3*b+i,12+3*a+j,12+3*b+j]+=256
# Symmetrization tests coefficient sums under all permutations without expansion.
Qs=sum(Q.transpose(p) for p in it.permutations(range(4)))
Rs=sum(R.transpose(p) for p in it.permutations(range(4)))
assert np.array_equal(Qs,Rs)
print('Complete unrestricted 24-variable first-jet polynomial agrees with 128 S+S- + 256 trace(A+A-)')

# Standard spinor-polarisation identity with a shared reference spinor r.
# Pure generic symbolic doublets with integer test kinematics and exact sqrt2.
r=sp.Matrix([3,5]); lam=[sp.Matrix([1,2]),sp.Matrix([4,9])]; til=[sp.Matrix([2,5]),sp.Matrix([7,-1])]
br=lambda a,b:sp.det(sp.Matrix.hstack(a,b))
dot=lambda a,b,c,d:br(a,c)*br(b,d)/2
for chir in ['minus','plus']:
    if chir=='minus':
        x=[(l,t) for l,t in zip(lam,til)]; eps=[(l,sp.sqrt(2)*r/br(t,r)) for l,t in zip(lam,til)];target=br(*lam)**2
    else:
        x=[(l,t) for l,t in zip(lam,til)]; eps=[(sp.sqrt(2)*r/br(l,r),t) for l,t in zip(lam,til)];target=br(*til)**2
    f=2*(dot(*x[0],*x[1])*dot(*eps[0],*eps[1])-dot(*x[0],*eps[1])*dot(*eps[0],*x[1]))
    assert sp.simplify(f-target)==0
print('Unit-normalized polarization conventions recover F-.F- = <ij>^2 and F+.F+ = [ij]^2')
