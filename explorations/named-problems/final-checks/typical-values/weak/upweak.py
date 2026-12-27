"""Zero count for both exact Gravity 13 layer rules. Run python3 -I upweak.py.
Integer interval arithmetic, Python 3.9 or newer. No third-party packages.
"""
from fractions import Fraction as Q
from math import isqrt, factorial, prod

D = 10**150
R = 625
N = 192
RULES = {
    "K5": "1 -11.162625 34.121125 -54.2645 47.01 -16.704",
    "K7": "1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331",
}


def require(condition):
    if not condition:
        raise ArithmeticError("An enclosure test failed")


def ceil(n, d):
    return -((-n)//d)


class Ball:
    """Inclusive bounds in multiples of 1/D."""
    def __init__(self, l, h):
        require(l <= h)
        self.l, self.h = l, h

    def __add__(self, other):
        return Ball(self.l + other.l, self.h + other.h)

    def __sub__(self, other):
        return Ball(self.l - other.h, self.h - other.l)

    def __mul__(self, other):
        a, b = self.l, self.h
        c, d = other.l, other.h
        v = a*c, a*d, b*c, b*d
        return Ball(min(v)//D, ceil(max(v), D))

    def scale(self, n, d=1):
        require(d > 0)
        a, b = self.l*n, self.h*n
        return Ball(min(a,b)//d, ceil(max(a,b), d))

    def inv(self):
        require(self.l > 0)
        return Ball(D*D//self.h, ceil(D*D, self.l))

    def sqrt(self):
        return Ball(isqrt(D*self.l), isqrt(D*self.h)+1)

    def size(self):
        return max(abs(self.l), abs(self.h))


def num(a):
    x = Q(a)
    return Ball(x.numerator*D//x.denominator, ceil(x.numerator*D, x.denominator))


def atan(m):
    p = sum(Q((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(120))
    return num(p) + Ball(0, ceil(D, 241*m**241))


zero = num(0)
one = num(1)
pi = atan(5).scale(16)-atan(239).scale(4)


def logtwo(scale, n):
    # 2 atanh(1/3). Sum positive rational terms and bound the tail.
    s = sum(2*scale//((2*j+1)*3**(2*j+1)) for j in range(n))
    return s, s+n+ceil(3*scale,3**(2*n+1))


ln2 = Ball(*logtwo(D,170))


def gamma_constant():
    # -integral of log(t) exp(-t) on [0, 512]. Guard digits for cancellation.
    G, n = 10**415, 2300
    lo, hi = logtwo(G,450)
    a = b = 0
    fac = 1
    for j in range(1,n+1):
        fac *= j
        low = (9*lo-ceil(G,j))*(512**j)//fac
        high = ceil((9*hi-G//j)*(512**j),fac)
        a += low if j%2 == 0 else -high
        b += high if j%2 == 0 else -low
    err = ceil(G*512**(n+2),fac)+ceil(513*G*2**512,5**512)
    return Ball((a-err)*D//G,ceil((b+err)*D,G))


gamma = gamma_constant()
require(0 < gamma.l < gamma.h < D and gamma.h-gamma.l <= 10)


def logpoint(x):
    # x is an exact positive integer in 1/D units.
    require(x > 0)
    k = 0
    while x < D:
        x *= 2
        k -= 1
    den = D
    while x >= 2*den:
        den *= 2
        k += 1
    z = num(Q(x-den,x+den))
    t, w = z, z*z
    s = ln2.scale(k)
    for j in range(170):
        s = s+t.scale(2,2*j+1)
        t = t*w
    return s+Ball(0,ceil(3*D,3**341))


def logball(x):
    return Ball(logpoint(x.l).l, logpoint(x.h).h)


def coeffs(label):
    a = list(map(Q,RULES[label].split()))
    B = 3*sum(c*sum(Q(1,j) for j in range(1,k+1)) for k,c in enumerate(a))
    b = [c/B for c in a]
    def moment(x,derivative=False):
        res = Q(0)
        for k,y in enumerate(b):
            term = y*prod(x+i for i in range(k))/factorial(k)
            if derivative:
                term *= sum(1/(x+i) for i in range(k))
            res += term
        return res
    for x in [Q(1,2),Q(1),Q(3,2)]:
        require(moment(x)==0)
    require(moment(Q(1),True)==Q(1,3))
    k = -3*moment(Q(3,2),True)/8
    require(k>0 and len(b)<=8)
    print(label,"B =",B,"kappa =",k,"* sqrt(6)",flush=True)
    return b, num(k)*num(6).sqrt()


def ultraviolet(b):
    # Bounds from sin(pi/16), cos(pi/4), and the first ten terms of exp(1).
    sinth = (num(2)-(num(2)+num(2).sqrt()).sqrt()).sqrt().scale(1,2)
    costh = num(2).sqrt().scale(1,2)
    e = sum(Q(1,factorial(k)) for k in range(10))
    t = e*Q(costh.l,D)
    sup = sum(abs(y)*(k/t)**k/factorial(k) for k,y in enumerate(b))
    U = 8*Q(pi.h,D)*sup/(R**2*Q(sinth.l,D)**3)
    require(U<1)
    print("outer upper x 10^6",ceil(U.numerator*10**6,U.denominator))


def series(b,kappa):
    # Output coefficients of D(-R y) = A(y) log(-R y) + B(y).
    c = pi.scale(1,24)
    logc = logball(c)
    psi = {1:zero-gamma-ln2.scale(2),2:zero-gamma}
    for j in range(3,2*N+20):
        psi[j] = psi[j-2]+num(Q(2,j-2))
    A,B = [zero,zero],[zero,kappa.scale(-R)]
    cj = pi*c.inv().scale(1,2)
    root = c.sqrt().inv()
    bases = [cj, (cj*root*pi.sqrt()).scale(R,16)]
    for j in range(2,N+1):
        cj = (bases[j%2]*c.inv()).scale(R*R,32*(j-1)*j*(j+1))
        bases[j%2] = cj
        u = j+2
        w = [num(y*prod(u+2*i for i in range(k))/(2**k*factorial(k))) for k,y in enumerate(b)]
        if j == N:
            ratio = (num(Q(u+14,2)).sqrt()*root).scale(2*R,4*(j+1)*(j+2))
            require(ratio.h*2 < D)
            E = Ball(0,sum(v.size() for v in w))
            err = (cj*E).scale(2*(N+20)).h
            require(err*10**40<D)
            return A,B,err
        L = ln2+(psi[2*j+2]+psi[2*j+4]).scale(1,2)
        F = sum((v*(L-(psi[u+2*k]-logc).scale(1,4)) for k,v in enumerate(w)),zero)
        A.append((cj*sum(w,zero)).scale((-1)**(j+1),2))
        B.append((cj*F).scale((-1)**j))


def shifted(C,t):
    # In-place Horner translation to C(t+u) with exact midpoint parameter t/D.
    n = len(C)
    l = [v.l for v in C]
    h = [v.h for v in C]
    for j in range(n-2,-1,-1):
        for k in range(j,n-1):
            l[k] += l[k+1]*t//D
            h[k] += ceil(h[k+1]*t,D)
    return list(zip(l,h))


def range_poly(C,t,w):
    a,*rest = shifted(C,t)
    rad = 0
    for l,h in reversed(rest):
        rad = ceil((max(abs(l),abs(h))+rad)*w,D)
    return Ball(a[0]-rad,a[1]+rad)


def certify(label):
    b,kappa = coeffs(label)
    ultraviolet(b)
    A,B,err = series(b,kappa)
    # Inner disc. Each A_j, B_j already contains R^j.
    E = err
    for j in range(2,N):
        z = (pi+ln2.scale(2)).h*A[j].size()+D*B[j].size()
        E += ceil(z*4, D*(4*R)**j)
    require(E<kappa.l)
    print("inner upper x 10^6",ceil(E*10**6,kappa.l))
    delta = D//(4*R)
    require(4*R*delta==D)
    require((pi*range_poly(A,delta,0)).l > err)
    stack = [(delta,D,0)]
    count = 0
    while stack:
        a,d,depth = stack.pop()
        t = (a+d)//2
        w = d-t
        H = range_poly(A,t,w)
        imag = pi*H
        safe = imag.h < -err or imag.l > err
        if not safe:
            real = range_poly(B,t,w)+H*logball(Ball(a*R,d*R))
            safe = real.l>err
        if safe:
            count += 1
            continue
        require(depth<25)
        stack += [(a,t,depth+1),(t,d,depth+1)]
    print("safe lip intervals",count,flush=True)


if __name__=='__main__':
    for label in RULES:
        certify(label)
