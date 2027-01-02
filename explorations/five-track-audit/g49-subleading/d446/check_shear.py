"""D446: exact baseline shear and concrete failed cutoff majorant."""
import sympy as S
import random
from math import pi,log,sinh
rng=random.Random(446)
def mat(a,b): return S.Matrix(a,b,lambda i,j:rng.randrange(-4,5))
def skew(n):
    X=mat(n,n)
    return X-X.T
I=S.eye(4)
for _ in range(40):
    A=skew(4); B=mat(4,6); D0=skew(6); V=skew(6)
    if D0.det()==0: continue
    M=A.row_join(B).col_join((-B.T).row_join(D0+V))
    K=D0.inv()*B.T
    T=I.row_join(S.zeros(4,6)).col_join(K.row_join(S.eye(6)))
    M2=T.T*M*T
    assert T.det()==1
    assert M2[:4,:4]==A+B*D0.inv()*B.T+K.T*V*K
    assert M2[:4,4:]==-B*D0.inv()*V
    assert M2[4:,4:]==D0+V
# Each spin eigenblock of longitudinal-only real SU(2) color-time system
# has one low constant Cartan row; any invertible heavy skew block gives 0.
for _ in range(40):
    D=skew(6); b=mat(1,6)
    if D.det()!=0: assert (b*D.inv()*b.T)[0]==0
print('exact shear and 1x1 skew Schur checks passed')

# Longitudinal path X=r sigma3+s sum cos(2pi n t) sigma1/n:
# boosted derivative row squared sum ~ sum r/max(r,n/s).
s=.1
for N in [8,64,512,4096]:
    r=N*N/s
    value=sum(r/max(r,n/s) for n in range(1,N+1))
    assert value==N
r=20; prev=0
for N in [16,128,1024,8192]:
    v=sum(r/max(r,n/s) for n in range(1,N+1))
    assert v>prev
    prev=v
print('exact finite sequence destroys uniform derivative-row HS majorant')

# Artificial positive mass weakening: free root boson ratio grows exp((1-sqrt(c))*sr).
def log_sinh(x): return x-log(2)+__import__('math').log1p(-__import__('math').exp(-2*x))
c=.25; s=.1
for r in [100,1000,10000]:
    v=log_sinh(s*r/2)-log_sinh(s*r*c**.5/2)
    assert abs(v-(1-c**.5)*s*r/2)<.01
print('constant-fraction mass weakening gives exponentially bad continuum ratio')

# Static 3x4 tangent SVD orbit Jacobian (no second FP factor).
r=S.symbols('r',real=True)
a,b,c,d,e,f=S.symbols('a b c d e f',real=True)
N=S.Matrix([[a,b,c],[d,e,f]])
J=(r*S.eye(2)).row_join(-N).col_join((-N.T).row_join(r*S.eye(3)))
assert S.expand(J.det()-r*(r*r*S.eye(2)-N*N.T).det())==0
print('exact tangent SVD radial-plus-orbit Jacobian passed')
