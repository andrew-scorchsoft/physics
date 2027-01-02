"""Compare two formulae for the source-free rectangle contribution to the second
mass derivative of the k-instanton N=2* Nekrasov factor (k = p*q).

(a) GIANT-PAPER-DRAFT.md, eq. (3.6), with J_N replaced by W = sum_l prod_{j!=l} R(x_l-x_j)
    (that is, no determinant insertion).
(b) arXiv:1912.13365v2, eqs. (3.48)-(3.50), obtained there from a pattern and proved only
    for a 1 x k rectangle. The contour integral is done on circles round z = x_j + i.

Agreement is a numerical check at sample points, not a proof.
"""
from mpmath import mp, mpf, mpc, exp, pi, diff

mp.dps = 30


def R(v, A, B):
    return (v + 1j*A)*(v + 1j*B)/(v*(v + 1j*(A + B)))


def W(x, A, B):
    total = mpc(0)
    for l in range(len(x)):
        term = mpc(1)
        for j in range(len(x)):
            if j != l:
                term *= R(x[l] - x[j], A, B)
        total += term
    return total


def manuscript(x, p, q):
    p, q = mpf(p), mpf(q)
    if p == q:
        return -2*W(x, p, p)/p
    dA = diff(lambda A: W(x, A, q), p)
    dB = diff(lambda B: W(x, p, B), q)
    return -2*(p + q)/(p*q)*W(x, p, q) + 2*(q - p)/(p*q)*(p*dA - q*dB)


def published(x, p, q, radius=mpf('0.2'), points=80):
    shifts = [a + b for a in range(p) for b in range(q)]
    f = mpf(2)*(p + q)*(q - p)**2/(p*q)
    const = mpf(4)/(1 + (p == q))*(mpf(1)/p**2 + mpf(1)/q**2)

    def integrand(z):
        prod = mpc(1)
        for xj in x:
            for k in shifts:
                prod *= (z - xj + k*1j)**2/((z - xj + k*1j)**2 + 1)
        extra = sum(1j*f/((z - xj + (p+q-1)*1j)*(z - xj + (q-1)*1j)*(z - xj + (p-1)*1j))
                    for xj in x)
        return prod*(const + extra)

    total = mpc(0)
    for xj in x:
        for m in range(points):
            w = radius*exp(2j*pi*m/points)
            total += integrand(xj + 1j + w)*1j*w/points
    return total


if __name__ == '__main__':
    worst = mpf(0)
    for x in ([mpf(0)], [mpf('0.3'), mpf('-0.9')], [mpf('0.3'), mpf('-0.9'), mpf('1.7')]):
        for p, q in [(1, 1), (1, 2), (1, 3), (2, 2), (1, 4), (2, 3), (2, 4), (3, 3), (3, 4)]:
            a, b = manuscript(x, p, q), published(x, p, q)
            worst = max(worst, abs(a - b))
            print(len(x), p, q, mp.nstr(a.real, 15), mp.nstr(b.real, 15))
    print('largest difference', mp.nstr(worst, 3))
    assert worst < mpf('1e-15')
