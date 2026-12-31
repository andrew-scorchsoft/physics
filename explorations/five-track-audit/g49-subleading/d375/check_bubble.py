"""D375. Two Fourier checks of the restricted D358 bubble, plus the variation test."""
from math import cos, e, exp, expm1, fsum, log, pi, sqrt

def divisors(k):
    return [n for n in range(1, k + 1) if k % n == 0]


def proper(k, y, area):
    # Midpoint quadrature in log X, all ordered factor pairs, with damping retained.
    out = []
    for j in range(2):
        terms = []
        for b in range(-1200, 1200):
            x = exp((b + 0.5) / 120)
            a = fsum(exp(-pi*y*(n*n*x + (k//n)**2/x)) for n in divisors(k))
            terms.append(2*sqrt(y/x)*a*(area*x/(8*pi))**j / 120)
        out.append(fsum(terms))
    return out


def determinant(k, y, area):
    # Sum m first by the exact circle determinant, sample the shear, project.
    # d/ds [-log(1 - 2 r cos + r²)], r = exp(-2π sqrt(n²y² - s z(1-z)/A)).
    # Integration over z contributes 1/6, the three cyclic channels a factor 3.
    out = [[], []]
    count = 128
    for b in range(count):
        phase = 2*pi*(b + 0.25)/count
        for n in range(1, 40):
            r = exp(-2*pi*n*y)
            c = cos(n*phase)
            det = 1 - 2*r*c + r*r
            prefactor = 2*cos(k*phase)/count
            out[0].append(-prefactor*log(det))
            out[1].append(prefactor*area/(8*pi*n)*2*r*(c-r)/det)
    return [fsum(v) for v in out]


def ratio(k, y, x):
    return fsum(exp(-pi*y*((n*n-1)*x + ((k//n)**2-1)/x)) for n in divisors(k))


def bound(k, y):
    return pi*y*(k*k-1) + fsum(1/(e*pi*y*(n*n-1)) for n in divisors(k) if n > 1)


def check():
    # Both functions strip 2π⁴ M_pl^-8 and keep the exponential.
    errors = [0.0, 0.0]
    for k in (1, 2, 3, 4, 6):
        for y, area in ((0.17, 1.7), (0.35, 0.08)):
            p8 = 2*exp(-2*pi*y*k)*fsum(1/n for n in divisors(k))
            reference = (p8, p8*area/(8*pi))
            for i, method in enumerate((proper, determinant)):
                for a, b in zip(method(k, y, area), reference):
                    errors[i] = max(errors[i], abs(a/b - 1))
    assert errors[0] < 1e-12 and errors[1] < 2e-9, errors
    print("Maximum relative errors (proper time, determinant)", errors)
    for y in (0.012, 0.16, 1, 3, 30):
        for k in (1, 2, 3, 4, 6, 12, 35):
            for b in range(-400, 401):
                x = exp(b/10)
                # Avoid cancellation of the n=1 term at large X.
                delta = expm1(-pi*y*(k*k-1)/x) + fsum(
                    exp(-pi*y*((n*n-1)*x + ((k//n)**2-1)/x))
                    for n in divisors(k) if n > 1)
                assert x*abs(delta) <= bound(k, y)*(1 + 1e-14)
                assert abs(ratio(k, y, x) - ratio(k, y, 1/x)) < 1e-14
    # This singular signed pair cancels from every p8 charge.
    y, a = 0.35, 2.0
    for area in (1, 2**-15, 2**-30):
        shifts = []
        for k in (1, 2, 3, 6):
            atoms = ((a, 1/area), (1/a, -1/area))
            low = fsum(w*ratio(k, y, x) for x, w in atoms)
            high = area/(8*pi)*fsum(w*x*ratio(k, y, x) for x, w in atoms)
            assert low == 0
            assert abs(high - (a - 1/a)*ratio(k, y, a)/(8*pi)) < 1e-15
            shifts.append(high)
        assert abs(shifts[1] - shifts[0]) > 0.04
    print("Pointwise bound and inversion pair passed")
    print("Charge two over one without damping, common bubble and D371", 1.5, 5*sqrt(2)/4)


if __name__ == "__main__":
    check()
