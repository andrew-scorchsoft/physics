"""Rouche certificate for the averaged midpoint volume table. python-flint 0.9.0."""
from math import factorial
from fractions import Fraction as Q
from flint import acb, arb, ctx

RULES = [
    ('1 -11.162625 34.121125 -54.2645 47.01 -16.704',
     '0.342854607053', '0.387406260006'),
    ('1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331',
     '0.307839091110', '0.344833450161')]


def ball(r):
    return arb(r.numerator)/r.denominator


def require(statement):
    if not statement:
        raise ArithmeticError("Failed strict ball inequality")


def certify(line, real, imag):
    a = list(map(Q,line.split()))
    B = 3*sum(x*sum(Q(1,i) for i in range(1,k+1)) for k,x in enumerate(a))
    weights = [ball(x/B/factorial(k)) for k,x in enumerate(a)]
    pi = arb.pi()
    c = pi/24
    q = acb(arb(real),arb(imag))
    alpha = arb('0.30')
    require(q.real-arb('1e-6') > alpha)

    def profile(v):
        return (-v).exp()*sum(w*v**k for k,w in enumerate(weights))

    # Exact decimal cell edges and levels with outward rounding.
    f = [profile(arb(2*j+1)/200) for j in range(6000)] + [arb(0)]
    require(all(abs(x)<1 for x in f))
    S = 2*f[0]/q**2
    S1 = acb(0)
    moment = arb(0)
    variation = arb(0)
    for j in range(1,len(f)):
        s = (arb(j)/100/c).sqrt().sqrt()
        delta = f[j]-f[j-1]
        x = s*q
        S += delta*s**2*x.bessel_k(2)
        S1 += delta*s**3*x.bessel_k(1)
        moment -= delta*s**2/2
        variation += abs(delta)
    D = 1-4*pi*S/q**2
    slope = 4*pi*(4*S/q+S1)/q**2
    M2 = 160*pi/alpha**6
    print(len(a),'layers, F0',B, 'M1',moment.str(16), 'variation',variation.str(8))
    print('centre',real,imag,'|D|',abs(D).str(8),'|derivative|',abs(slope).str(8))
    print('second derivative bound',M2.str(7))
    require(moment < 0)
    require(abs(D)<arb('1e-10'))
    require(abs(slope)>1)
    require(variation < 10)
    # Every monomial v^k exp(-v) is decreasing on v >= 60.
    tail = (-arb(60)).exp()*sum(abs(w)*60**k for k,w in enumerate(weights))
    print('analytic or continued midpoint tail bound',tail.str(6))
    require(tail<arb('1e-12'))
    for radius in ['1e-9','1e-6']:
        r = arb(radius)
        # Margin against a uniform change of levels bounded by 1e-11
        # and displacement of internal edges and cutoff by at most 1e-12.
        err = abs(D)+M2*r*r/2
        if radius == '1e-6':
            err += 8*pi*arb('1e-11')/alpha**4
            err += pi*variation*arb('1e-12')/(c*arb('0.005')).sqrt()/alpha**2
        require(err<abs(slope)*r)
        print('radius',radius,'error',err.str(8),'< linear', (abs(slope)*r).str(8))


if __name__ == '__main__':
    ctx.prec = 128
    for rule in RULES:
        certify(*rule)
