"""D94. Numerical kill tests in a coherent leading-soft model.
Run python numeric.py. No data files needed. Energies E=1, s=4.
"""
from math import cosh, sinh, tanh, pi, sqrt, log
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre, sici, entr
from scipy.stats import qmc

S = 4.0
RIGHT = pi / 2


def histories(angle, ref):
    # Signed difference of two balanced histories. Each tuple is (in, out).
    return [(a, sign * branch)
            for (start, end), branch in [((0., angle), 1), (ref, -1)]
            for a, sign in [(start, -1), (end, 1)]]


def lab(angle, ref=(0., 0.), rapidity=0., order=60, delay=None, ratio=1e4,
        comoving_band=False):
    """Lab angular integral, contracting each hard leg with both TT tensors.
    Return -ln |overlap| / (Gs ln ratio). For a delayed copy instead
    return -ln |overlap| / (Gs), delay = comoving time separation times
    upper frequency in the chosen band. Boost along z. Pair axes lie in xy.
    """
    if delay is not None:
        assert ref == (0., 0.)  # Apply copy phase to the entire difference.
    currents = histories(angle, ref)
    gamma, beta = cosh(rapidity), tanh(rapidity)
    x, w = roots_legendre(order)
    # Split the sphere at each boosted leg. Cluster both coordinates there.
    t, weight = ((x + 1) / 2)**2, w * ((x + 1) / 2)
    z = np.concatenate([beta + (end - beta)*t for end in (-1, 1)])[:, None]
    wz = np.concatenate([abs(end - beta)*weight for end in (-1, 1)])[:, None]
    nodes = sorted(set(a + d for a, _ in currents for d in [0, pi]))
    edges = nodes + [nodes[0] + 2*pi]
    pieces = [(a, (a+b)/2) for a, b in zip(edges, edges[1:])]
    pieces += [(b, (a+b)/2) for a, b in zip(edges, edges[1:])]
    phi = np.concatenate([a + (b-a)*t for a, b in pieces])
    wp = np.concatenate([abs(b-a)*weight for a, b in pieces])
    r = np.sqrt(1 - z*z)
    current = 0.
    for axis, sign in currents:
        for side in (-1, 1):
            c, s = side*np.cos(axis-phi)/gamma, side*np.sin(axis-phi)/gamma
            u, v = z*c - r*beta, s
            # 1 - n.v = |n-v|^2/2, stable even near a hard leg.
            den = ((r-c)**2 + v*v + (z-beta)**2)/2
            current += sign*gamma*(u+1j*v)**2 / (sqrt(2)*den)
    radial = 1.
    if delay is not None:
        hi = delay if comoving_band else delay * gamma * (1 - beta*z)
        radial = 2*(log(ratio) - sici(hi)[1] + sici(hi/ratio)[1])
    return np.sum(wz*wp*abs(current)**2*radial) / (4*pi*pi*S)


def comoving(angle, ref=(0., 0.), rapidity=0., power=18, delay=None, ratio=1e4):
    """Independent COM Sobol integration of the covariant contraction.
    Include a third dimension for direct integration in lab frequency.
    """
    if delay is not None:
        assert ref == (0., 0.)
    u, v, w = qmc.Sobol(3, scramble=True, seed=94).random_base2(power).T
    z = 2*u - 1
    r = np.sqrt(1-z*z)
    nx, ny = r*np.cos(2*pi*v), r*np.sin(2*pi*v)
    # Build null four-momenta in the COM and check both branch balances.
    momenta = []
    for axis, sign in histories(angle, ref):
        for side in (1., -1.):
            momenta.append(sign*np.array([1., side*np.cos(axis), side*np.sin(axis), 0.]))
    p = np.array(momenta)
    assert np.max(abs(p.reshape(2, 4, 4).sum(axis=1))) < 1e-14
    metric = np.diag([1., -1., -1., -1.])
    dots = p @ metric @ p.T
    inv = np.array([1/(e - px*nx - py*ny) for e, px, py, _ in p])
    square = np.einsum("ij,ik,jk->k", dots**2, inv, inv)
    if delay is not None:
        # Uniform lab frequency fraction y, phase from comoving frequency.
        y = 1/ratio + (1-1/ratio)*w
        phase = delay*y / (cosh(rapidity) + sinh(rapidity)*z)
        square *= (1-1/ratio)*4*np.sin(phase/2)**2/y
    return np.mean(square) / (pi*S)


def delay_quadrature(delay, ratio):
    """Rest frame radial check, resolving even a very long delay."""
    lo, hi = delay/ratio, delay
    low = 0.
    if lo < 1:
        low = quad(lambda x: 4*np.sin(x/2)**2/x, lo, min(hi, 1.))[0]
    if hi <= 1:
        return low
    lo = max(1., lo)
    # Oscillatory tails to infinity avoid integrating a huge finite interval.
    def tail(a):
        return quad(lambda x: 1/x, a, np.inf, weight="cos", wvar=1.)[0]
    return low + 2*(log(hi/lo) - tail(lo) + tail(hi))


def main():
    print("Exponent per Gs and log bandwidth, comparing with ZFL")
    print("deg   lab_GL       COM_Sobol    ZFL/2")
    for degrees in [0, 1, 10, 30, 60, 90, 135, 179]:
        theta = np.radians(degrees)
        x = np.sin(theta/2)**2
        known = 2*(entr(x)+entr(1-x))/pi
        a, b = lab(theta), comoving(theta)
        print(f"{degrees:3} {a:12.9f} {b:12.9f} {known:12.9f}")
        assert abs(a-known) < 1e-7 and abs(a-b) < 2e-5

    print("90 deg conversion, reference axes in degrees, same units")
    for start, end in [(0, 0), (0, 90), (0, 60), (90, 0), (30, 60)]:
        ref = tuple(np.radians([start, end]))
        a, b = lab(RIGHT, ref), comoving(RIGHT, ref)
        print(f"{start:2} -> {end:2} {a:12.9f} {b:12.9f}")
        assert abs(a-b) < 5e-5

    print("Rapidity, straight per Gs log bandwidth, delayed copy per Gs")
    print("delay times upper frequency = 3, bandwidth ratio = 10^4")
    print("chi   straight     COM band     lab band     lab (Sobol)")
    for chi in [0., 1., 2., 3., 4.]:
        straight = lab(RIGHT, rapidity=chi)
        com = lab(RIGHT, rapidity=chi, delay=3., comoving_band=True, order=100)
        a = lab(RIGHT, rapidity=chi, delay=3., order=100)
        b = comoving(RIGHT, rapidity=chi, delay=3., power=20)
        print(f"{chi:3.0f} {straight:12.9f} {com:12.9f} {a:12.9f} {b:12.9f}")
        assert abs(straight-2*log(2)/pi) < 1e-7 and abs(a-b) < 2e-5
        assert abs(com-lab(RIGHT, delay=3.)) < 1e-7
        assert abs(a-lab(RIGHT, rapidity=chi, delay=3., order=60)) < 1e-7

    print("lambda=1/T, R=Lambda*T. All exponents per Gs, COM")
    print("R       straight      matched delay=3/Lambda    delay=T/2")
    for ratio in [1e2, 1e4, 1e8, 1e16]:
        a, b = [lab(RIGHT, delay=d, ratio=ratio) for d in (3., ratio/2)]
        print(f"{ratio:.0e} {lab(RIGHT)*log(ratio):14.9f} {a:16.9f} {b:19.9f}")
        for value, delay in [(a, 3.), (b, ratio/2)]:
            check = 2*log(2)/pi * delay_quadrature(delay, ratio)
            assert abs(check-value) < 1e-7


if __name__ == "__main__":
    main()
