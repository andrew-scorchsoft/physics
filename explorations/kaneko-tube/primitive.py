"""Arb certificate for P(z)=int_0^z r(sqrt(u))du on 0<=z<=625/16."""
from fractions import Fraction
from math import comb, factorial
from flint import arb, arb_poly, ctx

RULES = {6:'1 -11.162625 34.121125 -54.2645 47.01 -16.704',
         8:'1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331'}
N = 768
Z = 625/16


def require(b):
    if not b:
        raise ArithmeticError("uncertified primitive bound")


def ball(x):
    return arb(x.numerator) / x.denominator


def monomials(layers):
    """P(Z*w) in odd powers w^(2n+1) up to n=N-1. Set prec >= 768."""
    a = [Fraction(x) for x in RULES[layers].split()]
    F = 3*sum(x*sum(Fraction(1,j) for j in range(1,k+1)) for k,x in enumerate(a))
    b = [ball(x/F) for x in a]
    require(sum(abs(x)/factorial(k) for k,x in enumerate(b)) < 60)
    V = arb.pi()*Z**2/24
    require(V < 200)
    # Verify 2*sum_{h>=0} (h+1)^7/8^h < 231 by a geometric tail.
    require(2*sum(Fraction((h+1)**7,8**h) for h in range(20))
            + 4*Fraction(21**7,8**20) < 231)
    require(60*231*2 < 32**3)
    B,S,P = [],[],[]
    D = arb(1)
    vpow = arb(1)
    for n in range(N):
        if n:
            D *= (2*n)**2*((2*n)**2-1)
            vpow *= V
        A = sum(x*comb(n,j)*(-1)**(n-j) for j,x in enumerate(b) if j<=n)
        B.append(D*A/factorial(n))
        Sn = B[n]+12*sum(B[j]*S[n-1-j] for j in range(n))
        S.append(Sn)
        if n < 32:
            require(abs(Sn)*factorial(n)<120*(n+1)**7*D)
        P.append(Sn*vpow*Z/((2*n+1)*D))
    # Ratio < 1/2 and tail, allowing up to four derivatives.
    require(200*Fraction(N+2,N+1)**7*Fraction(2*N+3,2*N+1)**4 < Fraction(N+1,2))
    require(2*120*(N+1)**7*arb(200)**N/factorial(N)*Z*(2*N+1)**4<arb('1e-65'))
    return P


def chebyshev(P):
    """Convert odd monomials of w to shifted Chebyshev T_k(2w-1)."""
    coef = [arb(0)]*(2*len(P))
    for n,p in enumerate(P):
        j = 2*n+1
        d = p * comb(2*j,j) / 4**j
        coef[0] += d
        d *= 2
        for k in range(1,j+1):
            d = d*(j+1-k)/(j+k)
            coef[k] += d
    return coef


def powers(coef):
    """Back to powers in z, with w=z/Z."""
    c = [arb(0)]*len(coef)
    prev,cur = [],[arb(1)]
    for a in coef:
        nxt = [arb(0)]*(len(cur)+1)
        for k,x in enumerate(cur):
            c[k] += a*x
            nxt[k] -= 2*x
            nxt[k+1] += 4*x/Z
        for k,x in enumerate(prev):
            nxt[k] -= x
        if not prev:
            nxt = [x/2 for x in nxt]
        prev,cur = cur,nxt
    return c



def bounds(co, deg=100):
    """Bound derivatives 0 through 4 via exact polynomial changes of variable."""
    coeff = powers(co[:deg+1])
    P = arb_poly(coeff)
    tail = [sum(abs(x)*i**(2*k) for i,x in enumerate(co) if i>deg)
            *(2/arb(Z))**k+arb('1e-65') for k in range(5)]
    sup = [arb(0) for k in range(5)]
    h = arb(Z)/512
    for j in range(256):
        Q = P(arb_poly([(2*j+1)*h,h]))
        for k in range(5):
            sup[k] = sup[k].max(sum(map(abs,Q.coeffs())) / h**k)
            Q = Q.derivative()
    return [x+y for x,y in zip(sup,tail)]


def primitive(layers=6, degree=110, eps='1e-6'):
    """Ascending powers in z on [0,625/16]. Check error below eps."""
    old = ctx.prec
    try:
        ctx.prec = max(768,old)
        co = chebyshev(monomials(layers))
        err = sum(abs(x) for x in co[degree+1:])+arb('1e-65')
        print('primitive',layers,'degree',degree,'error',err.str(8), flush=True)
        require(err<arb(eps))
        sup=bounds(co)
        print(layers,'bounds',[x.str(9) for x in sup],flush=True)
        for q,upper in zip(sup,("0.611","1.025","1.534","3.009","5.585")):
            require(q<arb(upper))
        return powers(co[:degree+1])
    finally:
        ctx.prec=old


if __name__ == '__main__':
    for ell in (6,8):
        primitive(ell,48,'1e-5')
