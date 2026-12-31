"""D315 adversarial controls. Independent Clifford highest-weight, measure and frame tests.
OpenAI Codex, 31 December 2026. Python 3, SymPy.
"""
from collections import defaultdict
from itertools import combinations
from sympy import Matrix, Rational, gamma, symbols, eye, I, zeros, simplify


def raise_spin(mask, i):
    # Fermion Fock space on five oscillators. Number minus 1/2 is the weight.
    # Positive simple roots c_i^+ c_{i+1} for i<4, and c_3^+ c_4^+.
    left, right = min(i, 3), min(i+1, 4)
    if mask & (1 << left) or bool(mask & (1 << right)) != (i < 4):
        return None
    # Adjacent indices, emptied or originally empty left site, so sign +1.
    return mask ^ (1 << left) ^ (1 << right)


def highest(q, parity):
    by_rank = defaultdict(list)
    states = [m for m in range(32) if m.bit_count() % 2 == parity]
    for basis in combinations(states, q):
        occ = [sum(m >> j & 1 for m in basis) for j in range(5)]
        if occ[1:] == [q//2]*4 and occ[0] >= q//2:
            by_rank[occ[0]-q//2].append(basis)
    result = []
    for rank in range(q//2+1):
        columns = by_rank[rank]
        rows = {}
        for j, basis in enumerate(columns):
            for i in range(5):
                for k, m in enumerate(basis):
                    dst = raise_spin(m, i)
                    if dst is None or dst in basis:
                        continue
                    after = sorted((*basis[:k], dst, *basis[k+1:]))
                    row = rows.setdefault((i, tuple(after)), [0]*len(columns))
                    row[j] += (-1)**abs(k-after.index(dst))
        result.append((len(columns), len(columns)-Matrix(list(rows.values())).to_DM().rank()))
    return result


for parity in [0,1]:
    for q in [2,4,6,8]:
        counts = highest(q, parity)
        assert [n for dim,n in counts] == [0]*(q//2) + [int(q == 8)]
        print('parity, q, (weight size, highest multiplicity)', parity, q, counts)

# For a mixed null k=e_1 +/- i e_5 take Gamma(k)=c0+c0^+ +/- i(c2+c2^+).
# On each Weyl module kernel -> left Spin(4) block is bijective for both signs.
# Holding this block fixed negates its complement under transverse reversal.
def gam(j):
    G = zeros(32)
    for m in range(32):
        G[m ^ (1<<j),m] = (-1)**(m & ((1<<j)-1)).bit_count()
    return G

for parity in [0,1]:
    source = [m for m in range(32) if m.bit_count()%2 == parity]
    left = [j for j,m in enumerate(source) if (m&3) in (0,3)]
    lifts = []
    for sign in [-1,1]:
        slash = gam(0) + sign*I*gam(2)
        assert slash*slash == zeros(32)
        null = Matrix.hstack(*slash[:,source].nullspace())
        assert null.shape == (16,8)
        lifts.append(null*null[left,:].inv())
    assert lifts[0]+lifts[1] == 2*eye(16)[:,left]
print('Mixed null momentum and transverse sign lifts OK')

# Leading zero-mode Grassmann coefficient is the determinant of the 8x8
# lambda-mu matrix, independent of the mu-mu entry by saturation.
a,b,c,d = symbols('a b c d')
W = Matrix([[a,b],[-d,c]])
assert W.diag(*([W]*4)).det().expand() == ((a*c+b*d)**4).expand()
shifts = []
for n in range(3):
    # d4w gives radial power 1, odd determinant 4, d6X gives -3.
    p = 1 + 4 - 3 + 2*n
    def moment(t):
        return gamma(Rational(p+t+1,2))/gamma(Rational(p+1,2))
    m = gamma(n+2)/gamma(n+Rational(3,2))
    assert simplify(moment(1)-m)==0
    shifts.append(simplify(3*moment(-1)/m))
assert shifts == [3,Rational(3,2),1]
print('Analytic neutral density shifts',shifts)

# Recover the annihilator of the frame map from its columns, with
# coefficients in the order a,b,c,d,e,f,g,k of POLES.
change = Matrix([[1,0,0,1,0,0],[-1,0,0,-1,0,0],[0,1,0,0,0,1],
                 [0,1,0,0,1,0],[1,0,0,0,-1,0],[0,0,1,0,0,1],
                 [0,0,-1,1,0,0],[0,0,1,0,1,0]])
normal = Matrix.hstack(*change.T.nullspace()).T
P = Matrix([[1,1,0,0,0,0,0,0],[1,0,1,-1,-1,-1,-1,0],[0,0,1,-1,0,-1,0,1]])
assert normal.rows == 3 and P.rank()==3 and normal.col_join(P).rank()==3
assert change.row_join(eye(8)[:,:3]).rank()==8
print('Regular block dimension, cokernel',change.rank(),normal.rows)

# Test a failure of the saturation argument once negative grades are admitted.
# Weight -4 from theta^8 w^2 times weight +4 from one mixed top scalar w^2.
assert simplify((gamma(3)/gamma(Rational(5,2))) /
                (gamma(2)/gamma(Rational(3,2)))) == Rational(4,3)
print('Negative-grade loophole moment ratio 4/3')
