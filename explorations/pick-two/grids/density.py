"""How many grids hold an event, how many events fall in a region, and do frames repeat?"""
import random, itertools, time
from collections import Counter
import numpy as np
from grids import *
random.seed(1)
def rnd(bits=400):
    while True:
        a = tuple(random.getrandbits(bits) - 2 ** (bits - 1) for _ in range(4))
        if sum(a) % 2 == 0: return a
# 1. a random event of the root grid: number of depth-k grids holding it.
# Random 400-bit coordinates make residues mod 2^j uniform to all depths used, so only sampling error is left.
S, K = 20000, 9
tot = np.zeros(K + 1); alive = np.zeros(K + 1); sq = np.zeros(K + 1)
for _ in range(S):
    lay = [((), rnd())]
    for k in range(K + 1):
        z = len(lay); tot[k] += z; sq[k] += z * z; alive[k] += z > 0
        lay = [((d,), cross(a, d)) for w, a in lay for d in DIRS if (not w or d != inv(w[-1])) and shared(a, d)]
print("k, mean number of depth-k grids holding a random root-grid event, error, (3/2)^k, fraction held at depth k")
for k in range(K + 1):
    m = tot[k] / S; print(k, round(m, 3), round(((sq[k] / S - m * m) / S) ** .5, 3), round(1.5 ** k, 3), round(alive[k] / S, 4))
# 2. exact share of the root grid's events that lie on every grid along a path, for k=1..4 (residues mod 4^k would be
# large, so use the lattice determinant: index of the sublattice, by integer elimination)
def kernel_mod4(basis, d):
    """basis: list of 4 integer vectors in the current grid; return a basis of those with u=0 mod 4, mapped across."""
    B = [list(b) for b in basis]; f = lambda b: (b[3] + d[1] * b[d[0]]) % 4
    idx = 1
    while True:
        nz = [b for b in B if f(b)]
        if not nz: break
        nz.sort(key=lambda b: (f(b) % 2 == 0, f(b)))
        p = nz[0]
        if f(p) % 2:
            q = pow(f(p), -1, 4)
            for b in B:
                if b is not p:
                    m = f(b) * q % 4
                    for j in range(4): b[j] -= m * p[j]
            for j in range(4): p[j] *= 4
            idx *= 4
        else:
            for b in B:
                if b is not p and f(b):
                    for j in range(4): b[j] -= p[j]
            for j in range(4): p[j] *= 2
            idx *= 2
    return [cross(tuple(b), d) for b in B], idx
F0 = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1)]
lay = [((), F0, 1)]
print("exact: k, paths, sum over depth-k grids of the shared fraction, spread of indices")
for k in range(1, 7):
    new = []
    for w, B, ix in lay:
        for d in DIRS:
            if not w or d != inv(w[-1]):
                B2, i2 = kernel_mod4(B, d); new.append((w + (d,), B2, ix * i2))
    lay = new
    turn = sum(Fr(1, ix) for w, _, ix in lay if all(w[j][0] != w[j + 1][0] for j in range(k - 1)))
    print(k, len(lay), sum(Fr(1, ix) for _, _, ix in lay), "| turning paths only:", turn, dict(Counter(ix for *_, ix in lay)) if k < 5 else "", flush=True)
