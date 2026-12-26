"""Referee check: 11D partial waves of Virasoro-Shapiro residues, by a different
formula from the author's.  In D=11 the Gegenbauer index is 4, so
z^m = sum_J (J+4) m! 3! / (2^m ((m-J)/2)! ((m+J)/2+4)!) C_J(z): all integers."""
from math import factorial as f
import sys
def first_bad(top):
    low = None
    for n in range(1, top+1):
        P = [1]
        for k in range(1, n):
            for _ in (0, 1):
                Q = [0]*(len(P)+1)
                for i, x in enumerate(P): Q[i] += (2*k-n)*x; Q[i+1] += n*x
                P = Q
        M = len(P)-1
        for J in range(0, M+1, 2):
            tot = 0; big = f(M//2)*f(M+4)
            for m in range(J, M+1, 2):
                tot += P[m]*f(m)*(big//(f((m-J)//2)*f((m+J)//2+4)) << (M-m))
            if tot <= 0: return n, J
        assert all(x == 0 for x in P[1::2])
    return None
def control():
    """rebuild z^6 from its coefficients at random rational points"""
    from fractions import Fraction as F
    def C(J, z):
        a, b = F(1), 8*z
        if J == 0: return a
        for k in range(1, J): a, b = b, (2*(k+4)*z*b-(k+7)*a)/(k+1)
        return b
    z = F(3, 7)
    return z**6 == sum(F((J+4)*f(6)*6, 2**6*f((6-J)//2)*f((6+J)//2+4))*C(J, z) for J in range(0, 7, 2))
assert control()
top = int(sys.argv[1]) if len(sys.argv) > 1 else 200
b = first_bad(top)
print("D=11, all even spins strictly positive to level %d:" % top, b is None, b or "")
