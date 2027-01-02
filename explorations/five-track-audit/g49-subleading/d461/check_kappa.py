"""Independent exact orientation check for the chosen-cell D461 normal spectator row."""
from fractions import Fraction as F
from itertools import combinations
import sympy as sp

# Matter OPE: V is an odd weight-1/2 primary. The G contour Ward on V G V†
# gives <GV GV†>=+partial_v<V V†> in the stated external order.
u, v, x, z = sp.symbols("u v x z", real=True)
C = sp.symbols("C", nonzero=True)
assert sp.diff(C/(u-v), v) == C/(u-v)**2
bc3 = (x-z)*(x-u)*(z-u)
desc_pair = sp.Rational(1, 4)/(u-v)**2  # two -1/2 picture coefficients
spectator = 1/(x-z)**2
omega4 = -bc3*desc_pair*spectator  # b_{-1} of last c, raw c(v)b(s)
assert sp.factor(omega4 + (x-u)*(z-u)/(4*(x-z)*(u-v)**2)) == 0
assert sp.limit(omega4.subs({x: 0, z: 1}), u, sp.oo) == sp.Rational(1, 4)

# Grouping the matter and bosonized ghosts produces the same odd phase
# for the ordinary four-form and the D394 vertical primitives.
def regroup_sign(orig, target, even=()):
    orig = [a for a in orig.split() if a not in even]
    target = [a for a in target.split() if a not in even]
    index = {a: i for i, a in enumerate(target)}
    p = [index[a] for a in orig]
    inversions = sum(a > b for a, b in combinations(p, 2))
    return inversions, (-1)**inversions

H = regroup_sign(
    "xc xE xp zc zE zp uc uA vc vA b",
    "xc zc uc vc b xE zE xp zp uA vA", ("uA", "vA"))
V = regroup_sign(
    "xc xd xE xp zc zE zp un uE uV vn vE vV rc rq rE b xi",
    "xc xd zc rc b xE zE uE vE rE rq un vn xi xp zp uV vV", ("rE",))
assert H == (15, -1) and V == (47, -1)

# Independent rational fixture for the D394 vertical orientation.
x, z, u, v, r, p = map(F, (0, 1, 2, 3, F(3,2), F(7,4)))
def G(p):
    return -1/((r-u)**2*(v-p)) + 1/((r-v)**2*(u-p))
K=(r-u)**2*(r-v)**2*(x-u)*(x-v)*(z-u)*(z-v)/(
    (r-x)**2*(r-z)**2*(x-z)**2*(u-v)**2)
vr=(x-z)**2*K*(G(p)-G(r))/16
vlog=-(r-x)*(r-z)*(x-z)*K*(G(p)-G(r))/16
assert (vr,vlog)==(F(4,15),F(1,5))
print("D461 kappa = +1/4 in D394 stripped convention; common odd phase and both fixtures pass.")

