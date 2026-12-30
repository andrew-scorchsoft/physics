#!/usr/bin/env python3
"""Referee 1: independent derivation of the X and X' operators, from fermionic oscillators (not gamma matrices).

SO(10) on the 16: occupation states of five oscillators, even number filled. Slots 0-2 are colour, 3-4 are weak.
A left-handed Weyl multiplet couples through psi^dag T^A sigmabar_mu psi. Since sigmabar_mu x sigmabar^mu = 2 eps eps,
exchange gives Sum_A T_IJ T_KL (psi_I^dag psi_K^dag)(psi_J psi_L), with NO sign from reordering J and L.
So X  gives (uc^dag q)(dc^dag l) and X' gives (uc^dag l)(dc^dag q) as contributions to the same operator."""
import itertools, numpy as np
st = [s for s in itertools.product((0, 1), repeat=5) if sum(s) % 2 == 0]; ix = {s: i for i, s in enumerate(st)}
def op(seq):                                   # seq of (slot, +1 create / -1 destroy), rightmost first
    M = np.zeros((16, 16))
    for s in st:
        t, sg = list(s), 1
        for k, c in reversed(seq):
            if (c > 0) == (t[k] == 1): sg = 0; break
            sg *= (-1)**sum(t[:k]); t[k] = 1 if c > 0 else 0
        if sg: M[ix[tuple(t)], ix[s]] = sg
    return M
# hypercharge and T3: Y = -(1/3)(n_col - 3/2) + (1/2)(n_weak - 1), T3 = (n3 - n4)/2 (one of the two equivalent choices)
Y = {s: -(sum(s[:3]) - 1.5)/3 + (s[3] + s[4] - 1)/2 for s in st}; T3 = {s: (s[3] - s[4])/2 for s in st}
kind = {(2/3, 1/6): 'u', (-1/3, 1/6): 'd', (0, -.5): 'nu', (-1, -.5): 'e', (-2/3, -2/3): 'uc', (1/3, 1/3): 'dc', (1, 1): 'ec', (0, 0): 'nc'}
K = {ix[s]: kind[min(kind, key=lambda q: abs(q[0] - Y[s] - T3[s]) + abs(q[1] - Y[s]))] for s in st}
print({k: list(K.values()).count(k) for k in kind.values()})
ex = lambda gens: np.einsum('aij,akl->ijkl', gens, np.transpose(gens, (0, 2, 1))) + np.einsum('aij,akl->ijkl', np.transpose(gens, (0, 2, 1)), gens)
cols, weak = range(3), (3, 4)
A = np.array([op([(c, 1), (w, -1)]) for c in cols for w in weak]); B = np.array([op([(c, 1), (w, 1)]) for c in cols for w in weak])
def yq(g): i, j = np.argwhere(g)[0]; return Y[st[i]] - Y[st[j]]
print('|Y| of the two sets:', {round(abs(yq(g)), 3) for g in A}, {round(abs(yq(g)), 3) for g in B})
X, Xp = (ex(A), ex(B)) if abs(abs(yq(A[0])) - 5/6) < 1e-9 else (ex(B), ex(A))
# complex generators E with a unit entry correspond to T/sqrt(2) in the usual normalisation: coupling (g/sqrt2) X_mu J^mu
I = lambda k: [i for i in K if K[i] == k]
def table(R1, R2, q, l):
    out = set()
    for i in I(R1):
        for k in I(R2):
            for j in I(q):
                for m in I(l):
                    x, xp = X[i, j, k, m] , Xp[i, m, k, j]            # (R1 q)(R2 l), and (R1 l)(R2 q)
                    x2, xp2 = X[i, m, k, j], Xp[i, j, k, m]
                    if any((x, xp, x2, xp2)): out.add((abs(x), xp/x if x else None, x2, xp2))
    return out
print('(uc dc)(u e):  |X|, X\'/X, X crossed, X\' crossed =', table('uc', 'dc', 'u', 'e'))
print('(uc dc)(d nu): |X|, X\'/X, X crossed, X\' crossed =', table('uc', 'dc', 'd', 'nu'))
s = set()
for i in I('uc'):
    for k in I('ec'):
        for j in I('u'):
            for m in I('d'):
                a, b, c = X[i, j, k, m], X[i, m, k, j], abs(Xp[i, j, k, m]) + abs(Xp[i, m, k, j])
                if a or b or c: s.add((abs(a), b/a, c))
print('(uc ec)(u d):  |X uc-u,ec-d|, ratio of uc-d,ec-u, any X\' =', s)
print('Vertex g/sqrt2, exchange g^2/(2M^2), times the 2 from sigmabar.sigmabar: two-spinor coefficient g^2/M^2.')
# the 2005 paper: rate prefactor (m^2)^2/(8 pi m^3 f^2) k^4 with f=139 MeV; correct is 1/(32 pi) C^2 with C = g^2/M^2
print('2005 prefactor k1^4/(8 pi) with k1=g/M, against C^2/(32 pi) with C=g^2/M^2: ratio %.1f' % ((1/8)/(1/32)))
