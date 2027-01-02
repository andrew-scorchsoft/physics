"""High precision fixed-point comparison. Python 3 and mpmath."""
from itertools import product
from functools import lru_cache

import mpmath as mp

mp.mp.dps = 90
delta = mp.mpf("1e-23")
e, f = 1+delta, 1-delta


@lru_cache(None)
def partitions(k, cap=99):
    if not k:
        return [()]
    return [(i,)+tail for i in range(1, min(k, cap)+1)
            for tail in partitions(k-i, i)]


def colored(k, n):
    if n == 1:
        for p in partitions(k):
            yield (p,)
    else:
        for i in range(k+1):
            for tail, p in product(colored(k-i, n-1), partitions(i)):
                yield (p,)+tail


def traced(X, diagrams):
    # (2.31) followed by Newton's identity for elementary symmetric functions.
    traces = [sum(x**r for x in X) for r in range(1, len(X)+1)]
    for x, Y in zip(X, diagrams):
        for a, height in enumerate(Y):
            for b in range(height):
                t = x+e*a+f*b
                for r in range(1, len(X)+1):
                    traces[r-1] += (t+e)**r+(t+f)**r-t**r-(t+2)**r
    pol = [mp.mpf(1)]
    for r in range(1, len(X)+1):
        pol.append(sum((-1)**(s-1)*traces[s-1]*pol[r-s]
                       for s in range(1, r+1))/r)
    return tuple(pol)


def full(X, k, u):
    # Direct mass derivative of all coloured partitions, including their source.
    ans = [mp.mpf(0)]*(len(X)+1)
    for Y in colored(k, len(X)):
        value, der = mp.mpf(1), mp.mpf(0)
        for x, diagram in zip(X, Y):
            for a, height in enumerate(diagram):
                for b in range(height):
                    for other, shape in zip(X, Y):
                        arm = sum(h > b for h in shape)-a-1
                        E = x-other-e*arm+f*(height-b)
                        denom = E*(E-2)
                        num = (E-1)**2+u
                        der, value = (der*num+value)/denom, value*num/denom
        for r, source in enumerate(traced(X, Y)):
            ans[r] += 2*der*source
    return ans


def rectangles(X, k):
    ans = [mp.mpf(0)]*(len(X)+1)
    for p in range(1, k+1):
        if k % p:
            continue
        A, B = e*p, f*(k//p)
        for x in X:
            weight = 2*(B-A)/(A*B*(e-f))
            # Characteristic polynomial, with the selected colour stripped.
            pol = [mp.mpf(1)]
            for y in X:
                if x != y:
                    s = x-y
                    weight *= (s+A)*(s+B)/(s*(s+A+B))
            for y in [t for t in X if t != x]+[x+A, x+B]:
                pol = [a+y*b for a, b in zip(pol+[0], [0]+pol)]
            for r in range(len(X)+1):
                if r:
                    pol[r] -= (x+A+B)*pol[r-1]
                ans[r] += weight*pol[r]
    return ans


if __name__ == "__main__":
    for n, limit in ((1, 10), (2, 7), (3, 6), (4, 4)):
        X = [mp.mpf(v)/29 for v in (5, -9, 13, 2)[:n]]
        for k in range(1, limit+1):
            expected = rectangles(X, k)
            for u in [0, -delta**2]:
                got = full(X, k, u)
                assert all(abs(a-b) < mp.mpf("1e-33")*(1+abs(b))
                           for a, b in zip(got, expected)), (n,k,u,got,expected)
        print("All traces through rank", n, "and charge", limit, "agree")
