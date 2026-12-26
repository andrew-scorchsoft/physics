"""Bounds on beta*d_beta R/R along a self-similar thermal branch.

Run python energy.py to regenerate energy.csv. The dimensionless inputs
are lambda, u=4*pi*T*Z and r=R/S_star. We set beta=1 and S_star=beta^4
at the comparison point. A derivative holds the physical duration fixed.
Profiles test the convex shape assumptions only. They are not asserted to
be solutions of an Einstein–scalar model or states of any specified CFT.
"""
import csv
from math import acos, acosh, atan, cos, cosh, log1p, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq


def primitive(x):
    """G(-log(1-x)) via the substitution x=q³, stable near zero."""
    q = x**(1/3)
    return -log1p(-q)+.5*log1p(q+q*q)+sqrt(3)*atan(sqrt(3)*q/(2+q))


def root_t(lam):
    """Largest root of t³-3t=2(1-lambda)/lambda."""
    rho = (1-lam)/lam
    t = 2*(cos(acos(rho)/3) if rho <= 1 else cosh(acosh(rho)/3))
    assert abs(t**3-3*t-2*rho) < 2.e-13
    return t


def envelope(lam, x, u):
    """Infer endpoint bounds given only lambda and the single pair (u,r)."""
    r = -log1p(-x)
    G = primitive(x)
    upper = 4-G*x**(2/3)/r
    # At a given endpoint y, the slowest profile joins the initial line
    # of slope lambda to the straight line through (x,y) and (1,1).
    def endpoint(w):
        return lam*x+(1-lam)*(x-w)/(1-w)

    def residual(fraction):
        w = fraction*x
        return (lam**(-2/3)*primitive(w)+primitive(endpoint(w))
                -primitive(lam*w)-u)/u

    assert residual(0.) < 1.e-11 and residual(1.) > -1.e-11
    if abs(residual(0.)) < 1.e-13:
        w = 0.
    elif abs(residual(1.)) < 1.e-13:
        w = x
    else:
        w = x*brentq(residual, 0., 1., xtol=2.e-14)
    return 4-u*endpoint(w)**(2/3)/r, upper


def profile(lam, w, width, power):
    """Convex power profile, kink or rounded kink with C³ joins."""
    if power:
        return lambda x: lam*x+(1-lam)*x**power, ()

    assert 0 <= width < min(w, 1-w)
    def shape(x):
        if x <= w-width:
            hinge = 0.
        elif x >= w+width:
            hinge = x-w
        else:
            t = (x-w+width)/(2*width)
            hinge = 2*width*t**4*(2.5-3*t+t*t)
        return lam*x+(1-lam)*hinge/(1-w)
    return shape, (w-width, w+width) if width else (w,)


def evaluate(lam, x, w=0., width=0., power=0):
    """Compute u by direct quadrature, independent of the closed envelope."""
    shape, breaks = profile(lam, w, width, power)
    def duration(x):
        # t=x*v³ removes the integrable t^(-2/3) singularity.
        def integrand(v):
            t = x*v**3
            return (t/shape(t))**(2/3)/(1-t)
        points = [(p/x)**(1/3) for p in breaks if p < x]
        val, err = quad(integrand, 0., 1., points=points,
                        epsabs=2.e-13, epsrel=2.e-13, limit=180)
        assert err < 3.e-11*val
        return 3*x**(1/3)*val

    u = duration(x)
    r = -log1p(-x)
    exact = 4-u*shape(x)**(2/3)/r
    lower, upper = envelope(lam, x, u)
    global_lower = 4-root_t(lam)**2
    assert global_lower-1.e-10 <= lower <= exact+1.e-10
    assert exact <= upper+1.e-10 and upper < 3
    if not power and not width:
        assert abs(exact-lower) < 1.e-10
    # Re-invert the profile at each displaced inverse temperature. No
    # analytic beta derivative or bound enters this finite difference.
    def cost(beta):
        ratio = brentq(lambda q: duration(x*q)-u/beta, .8,
                       min(1.2, 1+.5*(1-x)/x), xtol=5.e-15)
        return -beta**4*log1p(-x*ratio)
    h = .0002
    derivative = (cost(1-2*h)-8*cost(1-h)+8*cost(1+h)-cost(1+2*h))/(12*h*r)
    assert abs(derivative-exact) < 2.e-8
    name = 'power' if power else ('rounded' if width else 'kink')
    return dict(profile=name, lam=lam, power=power, switch=w, half_width=width,
                x=x, y=shape(x), u=u, r=r, universal_lower=global_lower,
                conditional_lower=lower, beta_energy_over_cost=exact,
                conditional_upper=upper, finite_difference=derivative,
                derivative_error=abs(derivative-exact))


def main():
    rows = [evaluate(lam, x, power=p)
            for lam, p in [(1., 2), (.8, 2), (.5, 3), (.25, 5)]
            for x in (.01, .3, .7, .95, .999)]
    for lam in (.8, .5, .25):
        # Approach the sharp constant by moving the kink towards x=0
        # and fixing lambda*w/y = t^(-3).
        t = root_t(lam)
        for w in (.01, .0001, 1.e-6, 1.e-8):
            y = lam*w*t**3
            x = w+(1-w)*(y-lam*w)/(1-lam*w)
            for width in (0., w*w):
                row = evaluate(lam, x, w=w, width=width)
                rows.append(row)
                if w == 1.e-8:
                    gap = row['beta_energy_over_cost']-row['universal_lower']
                    print(lam, row['profile'], row['beta_energy_over_cost'], gap)
                    assert abs(gap) < 1.e-6
        # Saturate the other conditional bound on a straight initial segment.
        row = evaluate(lam, .25, w=.5)
        assert abs(row['conditional_upper']-row['beta_energy_over_cost']) < 1.e-12
        rows.append(row)
    print('Maximum derivative error', max(row['derivative_error'] for row in rows))
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:v if k == 'profile' else f'{v:.15g}' for k, v in row.items()})


if __name__ == '__main__':
    main()
