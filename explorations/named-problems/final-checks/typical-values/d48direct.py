"""Certify K_1(s)=1 for the two absolute-weight rules, eps=3/100.

Run python3 -I d48direct.py (Python 3.9+, standard library only).
All arithmetic for the certificate is integer or rational. See d48direct.md.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm

D = 10**90
N = 3000  # retain n < N
K = 64    # retain k < K


def up(x, y):
    return -((-x)//y)


class I:
    """Closed interval with endpoints in units of 1/D."""
    def __init__(self, lo, hi):
        self.l, self.h = lo, hi
        if lo > hi:
            raise ArithmeticError("Empty interval")

    def __add__(self, b):
        return I(self.l+b.l, self.h+b.h)

    def __sub__(self, b):
        return I(self.l-b.h, self.h-b.l)

    def __mul__(self, b):
        v = [x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(v)//D, up(max(v),D))

    def __truediv__(self, b):
        if self.l < 0 or b.l <= 0:
            raise ArithmeticError("Invalid division")
        return I(self.l*D//b.h, up(self.h*D,b.l))

    def scale(self, a, b=1):
        if a < 0 or b <= 0:
            raise ArithmeticError("Invalid scale")
        return I(self.l*a//b, up(self.h*a,b))

    def sqrt(self):
        return I(isqrt(D*self.l), isqrt(D*self.h)+1)

    def log(self):
        if self.l < D//4 or self.h > D:
            raise ArithmeticError("Out of log range")
        z = (one-self)/(one+self)
        w = z*z
        total = zero
        for j in range(220):
            total = total + z.scale(2,2*j+1)
            z = z*w
        return zero - total - I(0,4*z.h)

    def show(self):
        scale = D//10**18
        return f"[{self.l//scale}, {up(self.h,scale)}] * 10^-18"


def num(a,b=1):
    return I(a*D//b, up(a*D,b))


zero, one = num(0), num(1)
ln2 = zero-num(1,2).log()


def euler():
    # Minus integral of exp(-u) log(u) on [0,100] and its tail.
    ln100 = ln2.scale(7)+num(100,128).log()
    total = zero
    for j in range(1,601):
        term = (ln100-num(1,j)).scale(100**j, factorial(j))
        total = total + term if j % 2 == 0 else total - term
    err = num(100**602,factorial(600)) + num(101*2**100,5**100)
    return total + I(-err.h,err.h)


def atan(m):
    s = sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(100))
    return num(s.numerator,s.denominator) + I(0,up(D,201*m**201))


gamma = euler()
pi = atan(5).scale(16)-atan(239).scale(4)
lam = pi.scale(25,18)
if not (0 < gamma.l < gamma.h < D and 3*D < pi.l < pi.h < 4*D):
    raise ArithmeticError("Constants out of range")


def weights(text):
    a = list(map(Q,text.split()))
    normal = 3*sum(c*sum(Q(1,i) for i in range(1,j+1))
                   for j,c in enumerate(a))
    b = [c/normal for c in a]
    if len(b) > 8 or max(map(abs,b)) > 55:
        raise ArithmeticError("Outside tail assumptions")
    c = [v*Q(3,97)**j for j,v in enumerate(b)]
    bot = lcm(*(v.denominator for v in c))
    top = [int(v*bot) for v in c]
    u = 1
    vals = []
    for n in range(N):
        w = abs(sum(comb(n,j)*v for j,v in enumerate(top)))
        vals.append(num(w*u,bot))
        u *= 97
        bot *= 100
    tail = Q(97,100)**N*sum(comb(N,j)*abs(v) for j,v in enumerate(c))
    tail /= 1-Q(97*(N+1),100*(N-6))
    if max(v.h for v in vals) >= 2*D or tail >= 2:
        raise ArithmeticError("Uniform weight test failed")
    return vals, tail


def harmonics(half):
    h = [zero]
    for i in range(N+K):
        h.append(h[-1]+num(2,2*i+(1 if half else 2)))
    return h


def moments(vals):
    # g = Gamma(n+(k+1)/2)/n!, h the digamma recurrence sum.
    hh = [harmonics(False), harmonics(True)]
    bases = [one,pi.sqrt()]
    out = []
    for k in range(K):
        half = (k % 2 == 0)
        h = hh[half]
        g = bases[half]
        bases[half] = g.scale(k+1,2)
        m = p = zero
        for n,y in enumerate(vals):
            term = g*y
            m = m+term
            p = p+term*h[n+k//2]
            g = g.scale(2*n+k+1,2*n+2)
        out.append((m,p))
    return out


def kernel(s, data, tail):
    q = Q(s)
    sq = num(q.numerator**2,q.denominator**2)
    r = sq.scale(1,4)/lam.sqrt()
    if not D//4 <= r.l <= r.h <= D//2:
        raise ArithmeticError("Outside series assumptions")
    arg = r.log()+gamma.scale(3,2)
    total = data[0][0]
    power = one
    harmonic = zero
    for k,(m,p) in enumerate(data[1:],1):
        power = power*r
        coeff = arg-harmonic.scale(2)-num(1,k)
        if k % 2 == 0:
            coeff = coeff-ln2
        term = m*coeff + p.scale(1,2)
        total = total+(power*term).scale(1,factorial(k)*factorial(k-1))
        harmonic = harmonic+num(1,k)
    # Integrated absolute tail for the log series and omitted Poisson counts.
    rem = Q(4*N*55*(N+3*K+10)*(N+K)**(K//2),factorial(K)*factorial(K-1))
    err = num(rem.numerator,rem.denominator).h
    total = total+I(-err,err+num(2*tail.numerator,tail.denominator).h)
    return (pi/(sq*lam.sqrt()))*total


def certify(label, coeff, left, right):
    vals,tail = weights(coeff)
    data = moments(vals)
    lo = kernel(left,data,tail)
    hi = kernel(right,data,tail)
    print(label,left,lo.show(),flush=True)
    print(label,right,hi.show(),flush=True)
    if not hi.h < D < lo.l:
        raise ArithmeticError("Root bracket not certified")


if __name__ == '__main__':
    certify('K5','1 -11.162625 34.121125 -54.2645 47.01 -16.704',
            '1.9341905119761','1.9341905119762')
    certify('K7','1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331',
            '1.8248619063773','1.8248619063774')
