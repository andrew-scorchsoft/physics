"""Checks for LIMIT.md, not a test on an experimental data set.

Run with Python and mpmath. Build in the physical control basis and
compare high-precision diagonalisation with polynomial bisection.
"""
from itertools import product

import mpmath as mp


def check(r, delta, h, z):
    a = 1-r
    eta = a-delta
    V = min(h/r, 1/delta)
    u = mp.sqrt(delta*V)/16
    v = mp.sqrt(1-u*u)
    P = u/(4*delta)
    F, W = mp.sqrt(delta), mp.sqrt(a)
    # Basis f, f_perp = v alpha + u beta, e
    A = a+delta*(u*u-2*u*v*P)
    B = a+a*(v*v+2*u*v*P)
    C = F*W*(u*v+(u*u-v*v)*P)
    J = mp.sqrt(r)*F*(u-v*P)
    K = mp.sqrt(r)*W*(v+u*P)
    initial = mp.matrix([[A,C,J],[C,B,K],[J,K,1]])
    floor = mp.eigsy(initial, eigvals_only=True)[0]
    expected = a*delta*(1+a-P*P+eta/delta*(1+a-a*u*u-r*u*u*P*P+2*a*u*v*P))
    assert floor > 0 and abs(mp.det(initial)-expected) < mp.mpf('1e-70')
    target = a*(1+z)
    spectrum, basis = mp.eigsy(initial + mp.diag([eta*z, 0, z]))
    idx = min(range(3), key=lambda i: abs(spectrum[i]-target))
    weight = basis[2,idx]**2
    bound = r*z**3/(P**2+z-z*z)
    error = target - spectrum[idx]
    assert 0 < error < bound and weight > a-h

    # Independently use the two-coordinate determinant in alpha,beta.
    # Evaluate det(H-target I + t I) and its probe cofactor.
    def data(t):
        A0, B0 = 1-z+t*(1/a+eta*u*u/(a*delta)), -z+t*(1/a+eta*v*v/(a*delta))
        C0 = P-t*eta*u*v/(a*delta)
        cofactor = A0*B0-C0**2
        return (r*(1+z)+t)*cofactor-r*(B0-2*P*C0+P*P*A0), cofactor

    lo, hi = 0, bound
    assert data(lo)[0] > 0 > data(hi)[0]
    for _ in range(90):
        mid = (lo+hi)/2
        if data(mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    assert abs(mid-error) < bound*mp.mpf('1e-24')
    independent_weight = data(mid)[1]/mp.diff(lambda t: data(t)[0], mid)
    assert abs(independent_weight-weight) < mp.mpf('1e-24')
    return floor, error/bound, (weight-(a-h))/h


if __name__ == '__main__':
    mp.mp.dps = 110
    cases = [
        check(r, d, h, z)
        for r, d, z in product(
            map(mp.mpf, ['0.22', '0.004', '1e-8', '1e-15']),
            map(mp.mpf, ['0.24', '0.00006', '1e-12', '1e-24']),
            map(mp.mpf, ['0.001', '0.0001', '0.00001']))
        for h in [mp.mpf('0.6'), 2*r]]
    print(len(cases), 'cases at', mp.mp.dps, 'decimal digits')
    for name, values in zip(['initial floor', 'error / bound', 'weight margin / h'],
                            zip(*cases)):
        print(name, mp.nstr(min(values), 18), 'to', mp.nstr(max(values), 18))
