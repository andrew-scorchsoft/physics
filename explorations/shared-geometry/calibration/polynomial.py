"""Exact identities in WINDOWS, not a performance or curvature test."""
from fractions import Fraction as F
from math import comb, ceil
import sympy as sp


def polynomial(c, m, n):
    return 3/c - 3*m/(n*c**2) + m*(m-1)/(n*(n-1)*c**3)


def verify():
    w, u, v, c = sp.symbols('w u v c', positive=True)
    p = 3/c - 3*w/c**2 + w**2/c**3
    assert sp.cancel(w*p - 1 + (1-w/c)**3) == 0
    difference = w*(1+u*p)*(1+v*p) - w*(1+u/w)*(1+v/w)
    assert all(sp.cancel(sp.diff(difference, w, i).subs(w, c)) == 0
               for i in range(3))
    for n in [4, 7, 13]:
        # Direct enumeration over success counts. No moment substitution.
        avg = sum(comb(n, m)*w**m*(1-w)**(n-m)*polynomial(c, m, n)
                  for m in range(n+1))
        assert sp.cancel(avg-p) == 0
    for floor in [F(1, 10), F(1, 4), F(1, 2), F(1)]:
        n = 1 + ceil(3/floor)
        cap = (1 + 3/floor + 1/floor**3)**2
        for centre in [floor, (floor+1)/2, F(1)]:
            values = [polynomial(centre, m, n) for m in range(n+1)]
            assert min(values) > 0 and (1+max(values))**2 <= cap
        print(f'joint floor {floor}, group {2*n+3}, cap {cap}')
    print('Exact binomial identities and cubic cancellation verified.')


if __name__ == "__main__":
    verify()
