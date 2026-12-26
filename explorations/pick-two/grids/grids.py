"""Exact integer construction of Leuenberger's graph M_n (arXiv:2110.03388, section 3).

Frame-grid F: integer (x,y,z,t) with x+y+z+t even. Links out of each vertex: six light-like
(+-1 in one space axis, t+1) and one time-like (t+2).
Interlacing in direction (axis i, sign s), with u=t+s*x_i and v=t-s*x_i (section 3.2.2):
    u = 2u',  2v = v',  other coordinates equal.
So a vertex of F is shared with that neighbour exactly when u = 0 mod 4.
M_n: a tree of frame-grids, each with six neighbours (+-x,+-y,+-z), cut at depth n. All grids go
through the same origin O, because the paper gives each grid the product of the *linear* maps.

An event of M_n is a class of (grid, coordinates). Because the grids form a tree, the grids that
hold an event form a connected subtree, so each event has one name: (word, a) at the grid nearest
the root.
"""
from fractions import Fraction as Fr
DIRS = [(i, s) for i in range(3) for s in (1, -1)]
LINKS = [tuple((s if j == i else 0) for j in range(3)) + (1,) for i, s in DIRS] + [(0, 0, 0, 2)]

def shared(a, d):
    return (a[3] + d[1] * a[d[0]]) % 4 == 0

def cross(a, d):
    """Coordinates of the shared vertex a on the neighbouring grid in direction d."""
    i, s = d
    u, v = a[3] + s * a[i], a[3] - s * a[i]
    u, v = u // 2, 2 * v
    b = list(a); b[3] = (u + v) // 2; b[i] = s * (u - v) // 2
    return tuple(b)

def inv(d):
    return (d[0], -d[1])

def boost(d):
    """Matrix taking coordinates on the neighbour d to coordinates on this grid (paper's matrix)."""
    M = [[Fr(int(r == c)) for c in range(4)] for r in range(4)]
    i, s = d
    M[i][i] = M[3][3] = Fr(5, 4); M[i][3] = M[3][i] = Fr(3 * s, 4)
    return M

def canon(w, a):
    while w and shared(a, inv(w[-1])):
        a = cross(a, inv(w[-1])); w = w[:-1]
    return w, a

def copies(w, a, n):
    """All (grid, coordinates) of the event with canonical name (w,a) in M_n."""
    out, stack = [], [(w, a)]
    while stack:
        w, a = stack.pop(); out.append((w, a))
        if len(w) < n:
            for d in DIRS:
                if (not w or d != inv(w[-1])) and shared(a, d):
                    stack.append((w + (d,), cross(a, d)))
    return out

def neighbours(e, n, directed=False):
    res = set()
    for w, a in copies(*e, n):
        for l in LINKS:
            res.add(canon(w, tuple(p + q for p, q in zip(a, l))))
            if not directed:
                res.add(canon(w, tuple(p - q for p, q in zip(a, l))))
    return res

def ngrids(n):
    return 1 + 6 * (5 ** n - 1) // 4
