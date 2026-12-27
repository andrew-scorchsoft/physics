"""Finite count variance bound from ABSOLUTE.md. Requires python-flint 0.9.0."""
from math import comb, factorial

from flint import arb, arb_poly, ctx

ctx.prec = 128
b = [arb(k)/79403 for k in (80000, -893010, 2729690, -4341160, 3760800, -1336320)]
kappa = 170737*arb(6).sqrt()/(8*79403)
z = arb(3)/20
N = 256
cut = 48
w = [factorial(2*j)*factorial(2*j+1) for j in range(cut+1)]
vmax = arb(1310)
assert arb.pi()/24 * 10**4 < vmax


def majorant(u):
    # e^{-V} times the Poisson polynomial is bounded by this quadratic.
    c = [(1+u)**i*(1+z)**i*x*x for i, x in enumerate(b)]
    f = [c[0], c[1], max((c[i]/(2*comb(i, 2))).upper() for i in range(2, 6))]
    step = (1+z)*(1+u)/z

    def factor(i, j):
        return 12*step*f[i]*w[i]*w[j-i-1]/w[j]

    # At n >= cut the sum of the three multipliers for g_n V^n
    # is below 1/4. The products in w[n-i-1]/w[n] decrease with n.
    assert sum(factor(i, cut)*vmax**(i+1) for i in range(3)) < arb(1)/4
    g = []
    for j in range(cut):
        term = f[j] if j < 3 else 0
        g.append(term + sum(factor(i, j)*g[j-i-1] for i in range(min(j, 3))))
    # For each new group of three the maximum is at most 1/4 of the
    # previous maximum. The omitted sum is at most the last maximum.
    g[-3:] = [2*x for x in g[-3:]]
    free = [(12*z*(1+u))**j/w[j] for j in range(cut)]
    assert 12*z*(1+u)*vmax*w[cut-1]/w[cut] < arb(1)/2
    free[-1] *= 2
    return arb_poly(g)*arb_poly(free)


def pulse():
    def value(i):
        x = arb(i)/N
        return (-(x*(1-x)).log()**2*2).exp()/N
    left = [value(i) for i in range(1, N//2+1)]
    upper = left + left[::-1]
    pair = arb_poly(upper)**2
    return sum(upper)**4, [pair[j] for j in range(2*N-1)]


def evaluate(T, u, transverse, pair):
    # For k=1/u, max_{j>=0} (j+1)/(1+u)^j occurs at k-1 and k.
    k = int((1/u).unique_fmpz())
    inflation = ((k+1)/(1+u)**k)**2*(2*u*T**4).exp()
    poly = majorant(u)
    C = arb.pi()/24*(T/N)**4
    total = arb(0)
    for i, mass in enumerate(pair):
        t = 3*N+i+2
        row = arb(0)
        for j in range(min(i+2, len(pair))):
            x = 3*N+j
            row += pair[j]*poly(C*(t*t-x*x)**2)
        total += row*mass
    return total*transverse*inflation*kappa**2/T**4


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    transverse, pair = pulse()
    for r, upper_limit in [(4, '1.6e-13'), (50, '0.65')]:
        u = arb(1)/r
        end = arb(101)/100 if r == 4 else arb(5)/2
        for T in (arb(1), end):
            bound = evaluate(T, u, transverse, pair)
            print('T', T.str(4), 'u = 1/'+str(r), 'bound', bound.str(9))
            assert bound < arb(upper_limit)
