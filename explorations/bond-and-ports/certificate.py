"""Exact bound on a field response. Floats only propose the positive vector."""
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix, bmat, csc_matrix, eye
from scipy.sparse.linalg import eigsh, splu
from sympy import Matrix


def graph(extra):
    # Disjoint left and right cores, then the bridge between their 5 ports.
    n = 20 + extra
    edges = []
    for offset in (0, 10):
        edges += [(offset+i, offset+j) for i, j in [(0, 1), (2, 3), (7, 8)]]
        for j, pair in enumerate(((0,3), (0,3), (0,2), (0,1), (1,2), (0,1)), 4):
            edges += [(offset+i, offset+j) for i in range(4)
                      if (i in pair) == (offset == 0)]
    route = [5, *range(20, n), 15]
    edges.extend(zip(route, route[1:]))
    m = np.zeros((n, n), dtype=int)
    for i, j in edges:
        m[i, j] = m[j, i] = 1
    # Exact calibration and non-permutation.
    s = 2*np.eye(n, dtype=int)
    for i in (0, 10):
        s[i:i+4, i:i+4] = np.ones((4,4), int) - 2*np.eye(4, dtype=int)
    p = [*range(10,20), *range(10), *reversed(range(20,n))]
    assert np.array_equal(s@s, 4*np.eye(n, dtype=int))
    assert np.array_equal(s@m@s, 4*m[p][:,p])
    assert np.array_equal(s[:,[4,14]], (2*np.eye(n, dtype=int))[:,[4,14]])
    cols = np.eye(n, dtype=object)[:,[4,14]]
    blocks = [cols]
    for _ in range(n-1):
        blocks.append(m@blocks[-1])
    rank = Matrix(np.hstack(blocks)).to_DM().rank()
    assert rank == n
    return m


def pair(m):
    # -4 H_relative after flipping the sign of the molecular basis.
    n = len(m)
    rows = [{} for _ in range(n*n+n)]
    for i in range(n):
        for j in range(n):
            r = rows[i*n+j]
            for k in map(int, np.flatnonzero(m[i])):
                r[k*n+j] = 1
            for k in map(int, np.flatnonzero(m[j])):
                r[i*n+k] = 1
            if i == j:
                r[i*n+j] = 8
                r[n*n+i] = rows[n*n+i][i*n+j] = 4
    assert all(rows[j][i] == w > 0 for i, r in enumerate(rows) for j,w in r.items())
    reached = {0}
    for _ in rows:
        reached |= {j for i in reached for j in rows[i]}
    assert len(reached) == len(rows)
    return rows


def apply(rows, v):
    return [sum(w*v[j] for j,w in r.items()) for r in rows]


def propose(rows):
    i,j,w = zip(*[(i,j,w) for i,r in enumerate(rows) for j,w in r.items()])
    a = coo_matrix((w,(i,j)),shape=(len(rows),)*2,dtype=float).tocsc()
    eig, vec = eigsh(a, k=1, which='LA', v0=np.ones(len(rows)), tol=1e-14)
    x = abs(vec[:,0])
    z = csc_matrix(x[:,None])
    # Fixed bordered solve as a preconditioner for integer residual refinement.
    lu = splu(bmat([[a-eig[0]*eye(len(rows)), z], [z.T, None]], format='csc'))
    v = [round(t*10**60) for t in x]
    for _ in range(5):
        av = apply(rows,v)
        norm = sum(t*t for t in v)
        ray = sum(t*u for t,u in zip(v,av))
        resid = [(ray*t-norm*u)/norm for t,u in zip(v,av)]
        dv = lu.solve(np.array(resid+[0.0]))
        v = [t+round(d) for t,d in zip(v,dv)]
    return v


def certify(extra):
    m = graph(extra)
    n = len(m)
    # Upper bound on the free adjacency spectral radius.
    test = np.ones(n, dtype=object)
    for _ in range(24):
        test = m@ test + test
    assert all(5*(m@test) < 22*test)
    rows = pair(m)
    v = propose(rows)
    assert min(v)>0
    ratios = [Fraction(a,b) for a,b in zip(apply(rows,v),v)]
    assert min(ratios) > Fraction(56,5)
    spread = max(ratios)-min(ratios)
    norm = sum(x*x for x in v)
    # Every component of the exact positive eigenvector divided by the trial
    # vector (equal norms) differs from unity by at most eps.
    eps = Fraction(1,10**10)
    assert (len(v)-1)*spread*norm < eps**2*min(v)**2
    def occ(port):
        weights = [int(i==port)+int(j==port) for i in range(n) for j in range(n)]
        weights.extend(2*int(i==port) for i in range(n))
        return Fraction(sum(q*t*t for q,t in zip(weights,v)), norm)
    left,right = occ(4),occ(14)
    assert left-right-8*eps > Fraction(1,200)
    print('extra, pair energy, Ql, Qr, contrast, error cap',extra,
          float(-max(ratios)/4),float(left),float(right),float(left-right),float(8*eps))


if __name__ == '__main__':
    for length in (0,2,4):
        certify(length)
