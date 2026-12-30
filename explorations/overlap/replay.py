"""Independent P70 check. Run after test_p70.py, passing its output path."""
import os
for tag in ['OPENBLAS','MKL','OMP']:
    os.environ[tag+'_NUM_THREADS']='1'
from ast import literal_eval
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import diags, csr_matrix, kron, eye
from scipy.sparse.linalg import splu, eigsh
from scipy.optimize import root


def inverse():
    a = diags([-1., 2., -1.], [-1, 0, 1], shape=(17, 17))
    b = eye(17)
    L = kron(a, eye(289))+kron(b, kron(a, b))+kron(eye(289), a)
    idx = 289*np.arange(4, 12)+17*8+8
    forcing = np.zeros((17**3, 8))
    forcing[idx, np.arange(8)] = 1
    return splu(L.tocsc()).solve(forcing)[idx]


def magnitude(matrix):
    return abs(np.linalg.eigvalsh(matrix)).max()


def audit(j, delta, G, boundary=0.):
    # Matter first, odd X and even ZZ, little-endian flags. No P70 imports.
    m = len(j)
    nlow = 2**(m//2)
    dim = 2**m*nlow
    rows = np.arange(dim)
    a, flip = [], []
    for i in range(m):
        bit = 2**(m+i//2)
        keep = rows ^ (1<<i)
        a.append((rows & (1<<i)) == 0)
        def step(cols, coeff):
            return csr_matrix((coeff, (rows, cols)), shape=(dim, dim))
        if i % 2:
            flip.append(step(keep, (((rows & bit)>0)==((rows & (bit*2))>0)).astype(float)))
        else:
            half = np.full(dim, .5)
            flip.append(step(keep, half)+step(keep ^ bit, half))
    a = np.array(a, dtype=float)
    base = delta*(m-a.sum(axis=0))
    rates = np.sqrt(j*delta)
    def matrices(u):
        s = 1-u/2
        H = diags(base+(j*s*s)@a) - sum(x*B for x, B in zip(s*rates, flip))
        deriv = [rates[i]/2*flip[i]-diags(j[i]*s[i]*a[i]) for i in range(m)]
        return H, deriv

    def spectral(u, count):
        H, deriv = matrices(u)
        if dim <= 128:
            vals, vectors = np.linalg.eigh(H.toarray())
        else:
            vals, vectors = eigsh(H, k=count, which='SA', tol=2e-13,
                                  v0=np.random.default_rng(730).standard_normal(dim),
                                  ncv=max(40, 3*count))
        psi = vectors[:, 0]
        q = np.array([-psi@(A@psi) for A in deriv])
        return vals, vectors, deriv, q

    # Solve scaled field stationarity with a multivariate hybrid solver.
    Ginv = np.linalg.inv(G)
    def balance(u):
        return Ginv@(u-boundary) - spectral(u, 1)[3]
    cap = G@j*(1-boundary/2)
    u = root(balance, boundary+0.5*cap, tol=2e-10).x
    assert abs(balance(u)).max() < 1e-8
    vals, vectors, deriv, q = spectral(u, nlow+1)
    f, psi = vals[0], vectors[:, 0]
    E = f + (u-boundary)@Ginv@(u-boundary)/2
    Q = sum(Ginv@(u-boundary))
    # All excited modes through nlow-1 exact numerically, all higher modes
    # bounded at once by their lowest gap. See CHECKS.md.
    g = vals[1]-f
    h = vals[nlow]-f
    assert g > 0 and h > 0
    assert np.all(u >= boundary-1.e-9) and np.all(u <= boundary+cap+1.e-9)
    Z = vectors[:, 1:nlow]/np.sqrt(vals[1:nlow]-f)
    low = vectors[:, :nlow]
    c, chi = 0., 0.
    radius = np.maximum(abs(u-boundary), abs(cap-u+boundary))
    for i, A in enumerate(deriv):
        C = A+diags(np.full(dim, q[i]))
        Y = C@Z
        off = np.linalg.norm(Y-low@(low.T@Y), ord=2)/np.sqrt(h)
        high = (abs(q[i])+j[i]*abs(1-u[i]/2)+rates[i]/2)/h
        c += radius[i]*magnitude([[magnitude(Z.T@Y), off], [off, high]])
        v = C@psi
        chi += np.linalg.norm(Z.T@v)**2+np.linalg.norm(v-low@(low.T@v))**2/h
    test = c + 2*magnitude(G)*chi
    return E, Q, g, h, c, test


def main(path):
    data = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith(('16 ', '64 ')):
            continue
        k, d, s = line.split(maxsplit=2)
        chain, values = s.split('|')
        data[int(k), int(d), literal_eval(chain)] = tuple(map(float, values.split()[:2]))
    assert len(data)==52
    kernel = inverse()
    out = []
    for (k,d,chain),(E,Q) in data.items():
        m = len(chain)
        for b in (0., -.0001, .0001):
            e,q,g,h,c,t = audit(np.array(chain), d, kernel[:m,:m]/k, b)
            diff = max(abs(e-E),abs(q-Q)) if b == 0. else 0.
            out.append((diff,g,h,c,t))
            if b == 0.:
                print(k,d,chain,'E Q gap high c test',e,q,g,h,c,t,flush=True)
    values=np.array(out)
    print('checks',len(out),'min',values.min(axis=0),'max',values.max(axis=0))
    assert values[:,0].max()<1.e-8 and values[:,-1].max()<1.


if __name__=='__main__':
    main(sys.argv[1])
