"""D164. Reproduce dimensionless bounds and controls. Standard library only."""
from math import ceil, comb, isclose, log, pi, sqrt
from statistics import NormalDist

C = 299792458.
KPC = 3.085677581e19
GM_SUN = 1.3271244e20
G = 6.67430e-11


def decade(q, w):
    if w == 0:
        return 1.
    d = (1 + 2*q + w)/w
    return (1 + 2*q) / (1 + 2*q + w) * (1 - 10**(-d))


def exterior(x):
    b = sqrt(1 - 2*x)
    return x*x/(b*(1-x+b))


def main():
    q = (200000/C)**2
    r = 10*KPC
    y = q/(1+2*q)
    print('q, cold solar masses, zero-mass pressure in Pa',
          q, r*y*C**2/GM_SUN, q*C**4/(4*pi*G*r*r))
    print('Decade floors', decade(q, 1), decade(q, (300000/C)**2))
    assert decade(q, 0) == 1
    assert 0.495 < decade(q, 1) < .495001
    assert .99999899 < decade(q, (300000/C)**2) < 1
    # Integrate saturated DEC independently by fourth-order Runge-Kutta.
    def slope(u):
        return q-(2+2*q)*u
    errors = []
    for n in (10, 20, 40, 80):
        h, u = log(10)/n, 0.
        for _ in range(n):
            a = slope(u)
            b = slope(u+h*a/2)
            c = slope(u+h*b/2)
            d = slope(u+h*c)
            u += (a+2*b+2*c+d)*h/6
        errors.append(abs(u/y-decade(q, 1)))
    print('RK4 absolute errors', errors)
    assert errors[-1] < 1e-8 and all(a > 12*b for a,b in zip(errors, errors[1:]))
    print('Fraction with total cap ten times cold mass', exterior(10*y)/q)
    assert 2.225e-5 < exterior(10*y)/q < 2.226e-5
    # Test the exact identity B-1 and the failure with exterior tension.
    for x in (.01, .12, .35):
        assert isclose(exterior(x), (1-x)/sqrt(1-2*x)-1, abs_tol=1e-15)
        assert x*x-x < 0  # Phi=-k/r at k/r=x, m=0
    assert exterior(.01) < .01/4  # the radial tension control exceeds this in magnitude
    normal = NormalDist()
    n = ceil((2*normal.inv_cdf(.95))**2)
    p = normal.cdf(.5)
    def err(k):
        return sum(comb(k,j)*p**j*(1-p)**(k-j) for j in range(k//2+1))
    print('Full readings, majority error at 17', n, err(17))
    assert n == 11 and err(17) < .05 < err(15)
    # Optical multiplier and the scale comparison.
    assert (1/sqrt(.75)-1)*9e-7/pi < .10*y
    assert isclose(-.2/log(.8), .896284, abs_tol=1e-6)
    assert isclose(2**.25, 1.189207, rel_tol=1e-6)


if __name__ == '__main__':
    main()
