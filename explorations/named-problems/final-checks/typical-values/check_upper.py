"""Integer check of all eight K_1 upper bounds in Appendix H.8.

Place beside bounds.py and run: python3 -I check_upper.py
Requires Python 3.8+ with the standard library only. Only the coefficient
literals are read from bounds.py. No decimal or floating-point arithmetic.
"""
import ast
from fractions import Fraction
from math import isqrt
from pathlib import Path

# A fixed-point integer z represents z / D. eps and s are in hundredths.
D = 10**60
N = 256


def ceil_div(a, b):
    return -((-a) // b)


def product(a, b):
    return ceil_div(a*b, D)


def sqrt_upper(a):
    return isqrt(a*D) + 1


def exp_neg(z):
    # exp(-z/D) <= (1 + (z/D)/2^80)^(-2^80). Round every step up.
    h = 1 << 80
    v = ceil_div(D*D*h, D*h + z)
    for _ in range(80):
        v = product(v, v)
    return v


def atan_interval(m):
    # The alternating series for atan(1/m) after 100 and 101 terms.
    lower = sum(Fraction((-1)**j, (2*j + 1)*m**(2*j + 1)) for j in range(100))
    return lower, lower + Fraction(1, 201*m**201)


# Machin's formula, with the signs taken into account.
a, b = atan_interval(5)
c, f = atan_interval(239)
PI_LO = int((16*a - 4*f)*D)
PI_HI = int((16*b - 4*c)*D) + 1


def coefficients():
    src = Path(__file__).with_name('bounds.py').read_text(encoding='utf-8')
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == 'coeff' for t in node.targets):
            return ast.literal_eval(node.value)
    raise ValueError('Could not find coefficient literals in bounds.py')


def upper(record, eps, s):
    literals, num, den = record
    coeff = list(map(Fraction, literals.split()))
    # Check F0 = 3 sum a_i H_i independently, then use b_i = a_i/F0.
    F0 = 3*sum(x*sum(Fraction(1, j) for j in range(1, i+1))
               for i, x in enumerate(coeff))
    if F0 != Fraction(num, den) or F0 <= 0:
        raise ValueError('Incorrect normalisation')
    if any(D % x.denominator for x in coeff):
        raise ValueError('Inexact coefficient conversion')
    v = [int(x*D) for x in coeff]

    def scale(x):
        return ceil_div(x*F0.denominator, F0.numerator)

    B = scale(max(map(abs, v)))
    W = 0
    for i in range(8*N):
        # Endpoints for volume pi*x^4/24, x in [i/N,(i+1)/N].
        a = PI_LO*i**4 // (24*N**4)
        b = ceil_div(PI_HI*(i+1)**4, 24*N**4)
        # Exclusive count powers (both endpoints), shared count (upper).
        lo, hi, shared = [D], [D], [D]
        for j in range(1, len(v)):
            lo.append(lo[-1]*a*(100-eps) // (j*D*100))
            hi.append(ceil_div(hi[-1]*b*(100-eps), j*D*100))
            shared.append(ceil_div(shared[-1]*b*eps, j*D*100))
        P = 0
        for k, mass in enumerate(shared):
            # Each polynomial endpoint here carries two factors of D.
            low = sum(t*(lo[r] if t >= 0 else hi[r]) for r, t in enumerate(v[k:]))
            high = sum(t*(hi[r] if t >= 0 else lo[r]) for r, t in enumerate(v[k:]))
            P += ceil_div(mass*max(high, -low)**2, D**4)
        M = min(B, scale(product(sqrt_upper(P), exp_neg(a*(200-eps)//200))))
        J = sqrt_upper(ceil_div(PI_HI*(s*(i+1) + 75*N), 200*N))
        # Integrate x dx exactly. The factor 4*pi/s^2 is applied last.
        W += ceil_div(J*exp_neg(D*s*i//(100*N))*M*(2*i+1), D*D*2*N*N)
    # Use sqrt(t^2-x^2) <= t in the remaining tail.
    W += ceil_div(B*exp_neg(8*s*D//100)*((8*s)**2 + 2400*s + 30000), D*s*s)
    return ceil_div(4*PI_HI*W*10000, D*s*s)


if __name__ == '__main__':
    records = coefficients()
    for name, tests in [('K5', [200, 204, 213, 239]), ('K7', [188, 191, 199, 222])]:
        for eps, s in zip([1, 3, 10, 30], tests):
            K = upper(records[name], eps, s)
            print(name, f'eps=0.{eps:02d}', f's={s//100}.{s%100:02d}',
                  f'K_1 <= {K//D}.{K%D:060d}')
            if K >= D or (eps == 3 and 1000*K >= 986*D):
                raise ArithmeticError('Certificate failed')
