"""Run with Python 3 and NumPy. No observational data or parameter fitting."""
from math import comb, log, isclose
import numpy as np


def matrix(counts):
    # Build full Hamiltonian on probe x bath. No block formula for evolution.
    d = [2, 4, 16, 32]
    levels = np.repeat(np.arange(4), d)
    size = len(levels)
    slots = [list(np.where(levels == j)[0]) for j in range(4)]
    bare = np.diag(np.r_[levels, levels+1]).astype(float)
    V = np.zeros_like(bare)
    for j, count in enumerate(counts):
        for _ in range(count):
            a, b = size + slots[j].pop(), slots[j+1].pop()
            V[a,b] = V[b,a] = 1
    assert np.array_equal(V@bare, bare@V)
    val, vec = np.linalg.eigh(bare + V)
    def U(t):
        return (vec * np.exp(-1j * t * val)) @ vec.T
    def step(rho, op):
        return op @ rho @ op.conj().T
    def reduced(rho):
        return np.trace(rho.reshape(2,size,2,size), axis1=1, axis2=3)
    g = .5 ** levels
    bath = np.diag(g / g.sum())
    area = np.tile(np.log(np.array(d)[levels]), 2)
    start = np.kron(np.diag([0., 1.]), bath)
    stop = step(start, U(np.pi/2))
    loss = reduced(stop)[0,0].real
    slope = (np.diag(stop - start) @ area).real / loss
    reset = np.kron(np.diag([1.,0.]),stop[:size,:size]+stop[size:,size:])
    flag = reduced(step(reset, U(np.pi/2)))[1,1].real
    assert np.allclose([loss,flag], [1/8,3/16], atol=1e-13, rtol=0)
    # Noncommuting controls and an unnormalised instrument branch.
    records = [np.linalg.eigvalsh(V)]
    for t in (0.3, 1.1, 2.4):
        rho = np.kron(np.array([[1,-1j],[1j,1]])/2, bath)
        for op in (U(t), np.kron([[1,1],[1,-1]],np.eye(size))/np.sqrt(2),
                   U(2*t), np.kron(np.diag([.3,1]), np.eye(size)), U(.7)):
            rho = step(rho, op)
            records.append(reduced(rho).ravel())
    return slope, np.concatenate(records)


def band(n, h):
    # q=1/h. Clear all denominators before differencing exponentially close values.
    m = n//4
    d = [comb(n,j) * (1+j%2) for j in range(m+1)]
    while len(d) < n+2:
        d.append(4*d[-1])
    assert all(x<y for x,y in zip(d,d[1:]))
    Z = sum(x*h**(n+1-j) for j,x in enumerate(d))
    count = [0,0]
    sums = [0.,0.]
    for j in range(n+1):
        assert comb(n,j) <= min(d[j:j+2])
        weight = comb(n,j)*h**(n-j)
        count[j%2] += weight
        sums[j%2] += (weight*h/Z)*log(d[j+1]/d[j])
    assert count[0]-count[1] == (h-1)**n
    assert sum(count) == (h+1)**n
    W = [v*h/Z for v in count]
    gap = (count[0]-count[1])*(h+1)/Z
    delta = sums[0]/W[0]-sums[1]/W[1]
    assert 0 < gap <= 2*((h-1)/(h+1))**n
    if n >= 512:
        assert max(abs(w-1/3) for w in W)<1e-8 and abs(delta-2*log(2))<1e-7
    print(n, h, 'W', *W, 'flag gap', gap, 'slope separation', delta)


if __name__ == '__main__':
    a,x = matrix([1,0,2])
    b,y = matrix([0,3,0])
    assert isclose(a,log(2)) and isclose(b,log(4))
    print('slopes', a, b, 'max residual', abs(x-y).max())
    assert abs(x-y).max() < 1e-12
    for n in [4, 16, 64, 128, 512, 1024]:
        for h in [8, 12, 16]:
            band(n, h)

