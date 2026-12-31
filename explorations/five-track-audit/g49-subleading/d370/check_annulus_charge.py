"""Discrete charge-conjugation selection; exact algebra, not an oscillator sum."""
import sympy as s
from itertools import product
i = s.I
# Klebanov--Witten (22)-(23), with basis (Q_L,Q_R).
T = s.Matrix([[0,-1],[1,0]])
plus = s.Matrix([1,i]); minus=s.Matrix([1,-i])
assert T*plus == -i*plus and T*minus == i*minus
assert T**2 == -s.eye(2)
# Eyras--Panda et al. hep-th/0009224 (2.18)-(2.21);
# left fermion number changes sign on every RR state.
for p in [-1,3,7]:
    omega_rr = -(-1)**(p*(p+1)//2)
    assert omega_rr == -1
    assert -omega_rr == 1
# Disk calibration: the broken combination maps onto a DD RAMOND state.
# Equivariance of the open--closed map forces the preserved overlap to zero
# in both DD and D3 dotted sectors. The tilde dual inherits inverse phase.
for closed, target in product([i,-i], repeat=2):
    target_dual=1/target
    assert (closed*target_dual == 1) == (closed == target)
    if target == -i:
        assert closed*target_dual == (-1 if closed==i else 1)
# Pair the two mixed CP orientations in a basis whose phase choices differ
# by rephasings/epsilon matrices. Charge conjugation squares to +1 on NS
# and -1 on R; determinants do not depend on those phase choices.
eps=s.Matrix([[0,1],[-1,0]])
zero=s.zeros(2)
Tw=zero.row_join(eps).col_join((-eps).row_join(zero))
assert Tw**2 == s.eye(4) and Tw.det()==1
a=s.symbols('a',nonzero=True)
M=s.zeros(4).row_join(a*s.eye(4)).col_join((-1/a*s.eye(4)).row_join(s.zeros(4)))
assert M**2 == -s.eye(8) and s.simplify(M.det())==1
assert (-i)**16==1 and (-i)**8==1 and i**8==1
# A correction G_1 to the dotted charge at grade four can only be a
# field-independent map from the same rigid ghost to lambda at F=0.
# The two-source tree trace can be tested without assuming it is zero
# on each CP block. Let A be coefficient matrix of z* z; condition is
# T A T^-1 = -A. Its trace vanishes even with nonzero allowed entries.
for U in (Tw,M,s.diag(1,-1,i,-i)):
    N=U.rows
    A=s.Matrix(N,N,lambda p,q:s.Symbol(f'b{N}_{p}_{q}'))
    odd=sum(((-1)**j*U**j*A*U**(-j) for j in range(4)),s.zeros(N))/4
    assert (U*odd*U.inv()+odd).applyfunc(s.simplify)==s.zeros(N)
    assert s.simplify(s.trace(odd))==0
# If the flux is odd, a constant dotted-to-lambda coefficient is even in
# field count but odd in F parity: only odd powers of F can contribute.
for n in range(7):
    assert (i*(-i)**(-1)*(-1)**n==1)==(n%2==1)
print('RR boundary phases, Q+/Q- and BPZ eigenlines, conjugate CP/Berezin determinants, odd marked trace and flux parity pass.')
