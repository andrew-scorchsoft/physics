"""Rational interlacing and occupation certificate for ATTACK."""
import certificate as c
import numpy as np
from fractions import Fraction

for length in (0, 2, 4):
    c.certify(length)
    m = c.graph(length)
    n = len(m)
    rows = c.pair(m)
    v = c.propose(rows)
    av = c.apply(rows, v)
    assert min(v) > 0 and all(1000*a > 11279*b for a,b in zip(av,v))
    r = [dict((j-1,w) for j,w in row.items() if j) for row in rows[1:]]
    a = 11.27*np.eye(len(r))
    for i,row in enumerate(r):
        for j,w in row.items():
            a[i,j] -= w
    t = [round(y*10**6) for y in np.linalg.solve(a, np.ones(len(r)))]
    assert min(t) > 0 and all(100*x < 1127*y for x,y in zip(c.apply(r,t),t))
    eps = Fraction(1,10**10)
    norm = sum(x*x for x in v)
    ratios = [Fraction(a,b) for a,b in zip(av,v)]
    assert (len(v)-1)*(max(ratios)-min(ratios))*norm < eps**2*min(v)**2
    def count(k, port):
        i,j = divmod(k,n)
        return (i==port)+(j==port) if i<n else 2*(j==port)
    d = sum((count(k,4)-count(k,14))*x*x for k,x in enumerate(v))
    assert Fraction(d,norm)-8*eps > Fraction(33,1000)
    weights = Fraction(v[4*n+4]**2-v[14*n+14]**2, norm)
    assert weights - 4*eps > Fraction(87,10000)
    print("gap and charge tests passed",length)
