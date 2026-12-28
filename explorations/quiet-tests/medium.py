"""D88 linear load tests. No data. Run with Python and mpmath."""
import cmath
import math

import mpmath as mp

mp.mp.dps = 55
q = mp.mpf(".01")
sound = mp.mpf(".1")
delta = mp.mpf("1e-6")
v = mp.mpf(".2")


def response(w):
    """On the upper lip at real positive w, and in the upper half plane."""
    def root(speed):
        arg = q**2 - (w / speed)**2
        if not mp.im(w) and mp.re(arg) < 0:
            return -1j * mp.sqrt(-arg)
        return mp.sqrt(arg)
    return ((1 + root(sound)) * (1 + root(1))) ** (-8)


def solve(mode):
    def dispersion(w):
        d = q**2 - w**2
        if mode == 'shear':
            return (v*q)**2 - w**2 + delta**2 * response(w)
        stress = w**2 + (d/2 if mode == 'Maxwell' else 0)
        return d**2 - delta**2 * response(w) * stress

    if mode == 'shear':
        w0 = v*q
        shift = delta**2 * response(w0)/(2*w0)
    else:
        w0 = q
        shift = delta * mp.sqrt(response(q))/2
    z = mp.findroot(dispersion, (w0+shift, w0+shift*mp.mpf('1.01')))
    assert mp.im(z) > 0 and abs(dispersion(z)) < mp.mpf("1e-45")
    return w0 + shift, z


def count(mode, centre, steps):
    """Independent float winding around predicted shift using wave stages
    and the unsimplified field and matter matrix determinant.
    No root search or fitted radius. Row scaling uses H=h/sqrt(16 pi G).
    """
    k, b, speed = float(q), float(delta), float(v)
    radius = 0.5 * centre.imag

    def det(w):
        h = 1
        for c in [0.1, 1.] * 8:
            h /= 1 + cmath.sqrt((k-w/c)*(k+w/c))
        d = (k-w)*(k+w)
        if mode == 'shear':
            # Matrix in (psi, H0, Hz) with both vector components retained.
            a00, a01, a02 = (speed*k-w)*(speed*k+w), 1j*k*b, 1j*w*b
            a10, a11 = 1j*k*b*h, d
            a20, a22 = -1j*w*b*h, d
            return a00*a11*a22 - a01*a10*a22 - a02*a20*a11
        contact = b*b/2 if mode == 'Maxwell' else 0.
        return d*(d-contact*h) - (1j*w*b)*(-1j*w*b*h)

    values = [det(centre + radius*cmath.exp(2j*math.pi*j/steps))
              for j in range(steps+1)]
    angles = [cmath.phase(y/x) for x, y in zip(values, values[1:])]
    assert max(map(abs, angles)) < .1
    return sum(angles) / math.tau


if __name__ == "__main__":
    for case in ('shear', 'tensor', 'Maxwell'):
        estimate, root = solve(case)
        print(case, "predicted / solved Im(a omega)",
              mp.nstr(estimate.imag, 10), mp.nstr(root.imag, 10))
        for n in (512, 2048):
            winding = count(case, complex(estimate), n)
            assert abs(winding-1) < 1e-7
            print(n, "winding", round(winding, 7))
    growth = (64*math.pi*6.67430e-11*5e17*.2*1.5e-9/299792458*math.sqrt(3))
    print("Long-wave example, inverse seconds", growth)
