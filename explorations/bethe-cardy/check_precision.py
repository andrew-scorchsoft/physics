"""High-precision B4 and D4 check of (3.12) at (3.15), arXiv:2612.35637.

Run python check_precision.py with mpmath. Track the zero-logarithm
branch in scaled variables with (B.10),(B.32). At the endpoint evaluate
Z and H independently with (A.4),(A.9),(A.12) and (D.2), including the
derivatives of the original products. Numerical evidence only.
"""
from itertools import combinations

from mpmath import mp


def roots(group):
    e = [mp.eye(4)[:, i] for i in range(4)]
    pos = [e[i]+s*e[j] for i, j in combinations(range(4), 2) for s in (1, -1)]
    if group == 'B':
        pos.extend(e)
    return pos


def potentials(eps):
    omega = eps * (1+mp.j*mp.sqrt(3))/2
    xi = [mp.mpc('.021', '.013'), mp.mpc('-.017', '.019'), mp.mpc('-.004', '-.032')]
    delta = [r*(omega-mp.mpf('.5'))/100+x for r, x in zip((62, 65, 73), xi)]
    assert abs(sum(delta)-(2*omega-1)) < 10*mp.eps
    for d, r, x, y in zip(delta, (62, 65, 73), (21, -17, -4), (13, 19, -32)):
        assert abs(1000*d-10*r*(omega-mp.mpf('.5'))-mp.mpc(x, y)) < 5000*mp.eps
    return omega, delta


def newton(pos, h, basic, p, omega, delta, tol):
    # Pair opposite roots in (B.10). For eta=+1 the fractional part is
    # Delta+1, and R(+x)-R(-x) has no constant term.
    tau = 2*mp.pi*mp.j
    q = mp.exp(-tau/omega)
    y = [mp.exp(-tau*(d+1)/omega) for d in delta]
    ratio = max(max(abs(z), abs(q/z)) for z in y)
    bound = ratio**mp.mpf('.6')
    terms = int(mp.ceil(mp.log(tol*mp.mpf('1e-10'))/mp.log(bound)))
    coeff = [sum((q/z)**m-z**m for z in y)/(1-q**m) for m in range(1, terms+1)]
    for _ in range(16):
        f = tau*h*(p-basic)
        jac = tau*h*mp.eye(4)
        for a in pos:
            z = mp.exp(tau*mp.fdot(a, p))
            assert ratio*max(abs(z), 1/abs(z)) < bound
            forward, reverse = 1, 1
            value = slope = 0
            for m, c in enumerate(coeff, 1):
                forward *= z
                reverse /= z
                value += c*(forward-reverse)/m
                slope += c*(forward+reverse)
            f += value*a
            jac += tau*slope*(a*a.T)
        if mp.norm(f, mp.inf) < tol:
            return p
        p -= mp.lu_solve(jac, f)
    raise ArithmeticError('Newton did not converge')


def products(pos, u, omega, delta, depth):
    """Return Z and its logarithmic derivative divided by 2 pi i."""
    tau = 2*mp.pi*mp.j
    q = mp.exp(tau*omega)
    powers = [q**k for k in range(depth+2)]

    def factor(x, gamma):
        z = mp.exp(tau*x)
        value, derivative = 1, 0
        for k in range(depth):
            a = powers[k]*z
            b = powers[k+1+int(gamma)]/z
            if gamma:
                value *= ((1-b)/(1-a))**(k+1)
                derivative += (k+1)*(a/(1-a)+b/(1-b))
            else:
                value *= (1-b)*(1-a)
                derivative += b/(1-b)-a/(1-a)
        return value, derivative

    value = mp.fprod(factor(d, True)[0]**4 for d in delta)  # Zero weights.
    gradient = mp.matrix(4, 1)
    for a in pos + [-b for b in pos]:
        x = mp.fdot(a, u)
        v, slope = factor(x, False)
        for d in delta:
            g, dg = factor(x+d, True)
            v *= g
            slope += dg
        value *= v
        gradient += slope*a
    return value, gradient


def evaluate(group, digits, steps):
    with mp.workdps(digits):
        pos = roots(group)
        h = 7 if group == 'B' else 6
        basic = sum(pos)/(2*h)
        tol = mp.mpf(10)**(12-digits)
        p = basic.copy()
        for k in range(steps+1):
            eps = (1+mp.mpf(4)*k/steps)/5  # 0.2 through 1.
            omega, delta = potentials(eps)
            p = newton(pos, h, basic, p, omega, delta, tol)
        assert mp.norm(newton(pos, h, basic, basic.copy(), omega, delta, tol)-p,
                       mp.inf) < tol
        u = omega*p
        # At the endpoint the ordered coordinates in the omega direction
        # and the centre identifications give the orbit used in (3.12).
        b = [x.imag/omega.imag for x in u]
        assert all(b[i] > b[i+1] for i in range(3))
        assert max(abs(x-y*omega) for x, y in zip(u, b)) < mp.mpf('.25')
        assert abs(p[0]-mp.mpf('.5')) < tol
        if group == 'D':
            assert abs(p[3]) < tol and abs(p[1]+p[2]-p[0]) < tol
        else:
            assert b[-1] > 0

        q = mp.exp(2*mp.pi*mp.j*omega)
        depth = int(mp.ceil(-(digits+15)*mp.log(10)/mp.log(abs(q))))
        z, grad = products(pos, u, omega, delta, depth)
        # Direct ratios (A.9) and their gradients in coroot coordinates.
        e = [mp.eye(4)[:, i] for i in range(4)]
        basis = [e[i]-e[i+1] for i in range(3)]
        basis += [2*e[3] if group == 'B' else e[2]+e[3]]
        extra = [e[0]] + ([sum(e)/2] if group == 'D' else [])
        jac = mp.matrix(4)
        error = 0
        for i, v in enumerate(basis+extra):
            shifted, derivative = products(pos, u-omega*v, omega, delta, depth)
            error = max(error, abs(shifted/z-1))
            if i < 4:
                for j, w in enumerate(basis):
                    jac[i, j] = mp.fdot(derivative-grad, w)
        assert error < 100*tol
        cartan = mp.fprod(1-q**k for k in range(1, depth+1))**8
        # Divide out Gamma_Z, which is all that remains of orbit size / |W|.
        dim = 2*len(pos)+4
        leading = -mp.pi*mp.j*dim*mp.fprod(delta)/omega**2
        remainder = mp.log(cartan*z/mp.det(jac)*mp.exp(-leading))
        return remainder, error


if __name__ == '__main__':
    mp.dps = 70
    values = {}
    for group in ('B', 'D'):
        value, residual = evaluate(group, 70, 8)
        coarse, _ = evaluate(group, 54, 4)
        assert abs(value-coarse) < mp.mpf('1e-40')
        print(group+'4', mp.nstr(value, 45), 'max |Q-1|', mp.nstr(residual, 3))
        values[group] = value
    print('B4 minus D4', mp.nstr(values['B']-values['D'], 45))
