"""Enclose the signed endpoint factors in SPECTRAL.md with python-flint 0.9.0.

Run from any directory. Four workers by default. All error decisions are
made with real or complex balls, even when a float suggests a subdivision.
"""
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'smearing-limit'))
from check_mean import coefficients, series
from flint import arb, acb, acb_poly, ctx

ctx.prec = 448
pi = arb.pi()
kappa = arb(6).sqrt()*170737/(8*79403)
a, b, tail = series(coefficients(), kappa, pi, 200, 625)
b[0] = -1
# F and G/z^2 as A log z + B
A, B = [-v for v in a], [-v for v in b]
P = [v/((j+1)*(j+2)*(j+3)) for j, v in enumerate(A)]
Q = [(v-A[j]*sum(arb(1)/(j+i) for i in (1,2,3))) /
     ((j+1)*(j+2)*(j+3)) for j, v in enumerate(B)]
coeff = list(map(acb_poly, (A, B, P, Q,
    [(j+2)*v for j,v in enumerate(P)],
    [(j+2)*v+P[j] for j,v in enumerate(Q)])))
lam = arb('1.259323972', '1.00001e-9')
box = 416
low = box / 2**24


def l1(p):
    return sum(abs(v) for v in p.coeffs())


def series_disk(z, r, primitive=0):
    """Power coefficients on z + r X, |X|<=1, with a uniform residual."""
    mag = abs(z)
    assert mag+r <= 625 and r < mag and mag-r > arb(2)**-18
    u = acb_poly([z, r])
    i = 2*int(primitive)
    left, right = coeff[i](u), coeff[i+1](u)
    ratio = r/mag
    power = -r/z
    length = 64
    mass = l1(left)
    while not mass*ratio**length/(1-ratio) < arb('1e-23'):
        length += 64
        assert length <= 4096
    terms = [z.log()]
    q = power
    for j in range(1, length):
        terms.append(-q/j)
        q *= power
    p = left*acb_poly(terms)+right
    if primitive:
        p = p*u**(3-int(primitive))
    # MEAN bounds both tails on these discs, even for continued logarithms.
    residual = arb('1e-16') if primitive else arb('1e-22')
    return p, residual


def small_poly(p, err, ratio, degree=58):
    # Nodes are strictly inside the proof disc.
    rem = sum(abs(v) for v in p.coeffs()[degree:])*ratio**degree + err
    radius = arb(0, rem.upper())
    return p.truncate(degree), acb(radius, radius)


def bound_cut(a, b, sign, depth=0):
    """Both half axes, using the upper lip when x is negative."""
    assert depth < 23
    z, r = acb(sign*(a+b)/2), arb((b-a)/2)
    if r <= abs(z)*0.5:
        p, e = series_disk(z, r)
        mass = l1(p)+e
        if (mass < 4 and arb(b)**2*mass < 2000
                and abs(1-p[0])-(mass-abs(p[0])) > arb('.02')):
            gp, error = series_disk(z, r, 2)
            if l1(gp)+error < 8:
                return 1
    return (bound_cut(a, (a+b)/2, sign, depth+1)
            + bound_cut((a+b)/2, b, sign, depth+1))


def global_checks():
    n = sum(bound_cut(.25,625.0,sign) for sign in (-1,1))
    print("axis intervals", n, flush=True)
    # Bound on (k(V)-b0)/V along rays |arg V| <= pi/2.
    b = coefficients()
    c = pi/24
    # On the rotated ray the polynomial terms need a bound valid at
    # arbitrary radius. Choose a positive cos(4 theta).
    theta = pi/10
    scale = (4*theta).cos()*arb(1).exp()
    from math import factorial
    derivative = abs(b[0])+sum(abs(b[j])/factorial(j) *
                (1 if j==1 else ((j-1)/scale)**(j-1)) for j in range(1,6))
    outer = 8*pi*abs(b[0])+4*pi*c*derivative*384/(625**2*theta.sin()**7)
    assert outer < 2000
    for sign in (-1,1):
        gp, e = series_disk(acb(sign*625), arb(0), 2)
        assert abs(gp[0])+e < 3


@lru_cache(None)
def nodes(n):
    with ctx.workprec(448):
        return [arb.legendre_p_root(n, j, weight=True) for j in range(n)]


@lru_cache(None)
def axis(y, k, n, j):
    c = y+k*nodes(n)[j][0]
    z = acb(0, c)
    g = z*z*(coeff[2](z)*z.log()+coeff[3](z))
    gp = 2*g/z+z*z*(coeff[2].derivative()(z)*z.log()
                        +coeff[2](z)/z+coeff[3].derivative()(z))
    noise = arb(0, '1e-30')
    return g+acb(noise, noise), gp+acb(noise, noise)


def integrate(rect):
    x, h, y, k = rect
    z = acb(x, y)
    # Enclose a Bernstein 2.5 ellipse in either variable with the other real.
    r = arb(h+k+0.5*max(h, k))
    mag = abs(z)
    if r > mag*arb('.73') or mag+r > 625:
        return None
    p, err = series_disk(z, r)
    fmax = l1(p)+err
    denom = abs(1-p[0])-(fmax-abs(p[0]))
    if not denom > arb('.02')*min(arb(1), mag):
        return None
    g, eg = series_disk(z, r, True)
    if abs(x) <= 1.5*h:
        # For the interval touching zero the interpolated argument lies
        # in the upper half-plane throughout either one-variable ellipse.
        if not 1.5*h < y-k:
            return None
        hmax = arb(4)
    else:
        # G(iY), G'(iY) use the bound on F on the upper half-plane.
        u = arb(y+1.5*k)
        hmax = 6*(l1(g)+eg+u*u+2*u*(abs(x)+1.5*h))/(arb(abs(x))-1.5*h)**2
    bound = (y+1.5*k)*((fmax+hmax)/denom + hmax)**2
    n = 8
    unit = h*k/(16*pi**3*lam**2)
    while not 64*unit*bound*arb('2.5')**(-2*n) < arb('1e-10'):
        n += 2
        assert n <= 64
    ratio = (arb(h)**2+arb(k)**2).sqrt()/r
    p, err = small_poly(p, err, ratio)
    g, eg = small_poly(g, eg, ratio)
    row = []
    for j, (s, w) in enumerate(nodes(n)):
        yy = y+k*s
        base, slope = axis(y,k,n,j)
        row.append((yy, w, base, slope))
    with ctx.workprec(92):
        out = [arb(0)]*4
        for yy, wy, base, slope in row:
            for t, wt in nodes(n):
                xx = x+h*t
                arg = acb(xx-x, yy-y)/r
                F = p(arg)+err
                H = 6*(g(arg)+eg-base-xx*slope)/xx**2
                R = F/(1-F)
                C = (F-H)/(1-F)
                vals = [abs(C)**2, (C*R.conjugate()).real, abs(R)**2, abs(H)**2]
                for i,v in enumerate(vals):
                    out[i] += v*wy*wt*yy
        return [unit*v+arb(0,'1e-10') for v in out]


def row(args):
    left, right, sign = args
    stack = [(0., float(box), left, right)]
    out = [arb(0)]*4
    n = 0
    while stack:
        x1, x2, y1, y2 = stack.pop()
        h, k = (x2-x1)/2, (y2-y1)/2
        v = integrate((sign*(x1+h), h, y1+k, k))
        if v is not None:
            out = [x+y for x,y in zip(out,v)]
            n += 1
            continue
        assert min(h,k) > 2.**-24
        if h>=k:
            stack.extend([(x1,x1+h,y1,y2),(x1+h,x2,y1,y2)])
        else:
            stack.extend([(x1,x2,y1,y1+k),(x1,x2,y1+k,y2)])
    return n, [v.str(25) for v in out]


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    global_checks()
    totals = [arb(0)]*4
    x = low
    jobs = []
    while x < box:
        jobs.extend([(x, 2*x, i) for i in (1,-1)])
        x *= 2
    with Pool(4) as pool:
        for n, result in pool.imap_unordered(row, jobs):
            totals = [v+arb(t) for v,t in zip(totals,result)]
    print("Compact integrals", *(v.str(10) for v in totals))
    M, S, W, U = totals
    rr = (1-W).sqrt()
    hh = (arb("3.8914433555","6.51e-9")-U).sqrt()
    # On the missed strip, use |R|<=4.1/|z| near zero, <=51 elsewhere.
    strip = ((17*pi*low + box*low**2*51**2)/(16*pi**3*lam**2)).sqrt()
    d = ((arb("1.24")*rr)**2 + 25*strip**2).sqrt()
    lower = M+(hh-d)**2
    upper = M+(hh+d)**2
    assert hh>d
    inner = S+arb(0,(rr*(hh+d)).upper())
    print("Mass bounds",lower.str(9),upper.str(9),"Overlap",inner.lower().str(8),inner.upper().str(8))
    assert lower > arb('5.23') and upper < arb('5.46')
    assert inner > arb('1.12') and inner < arb('1.23')


if __name__ == '__main__':
    main()
