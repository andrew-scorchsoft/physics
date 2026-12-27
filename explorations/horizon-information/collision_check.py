"""Nonlinear characteristic quadrature for collision.md. Requires NumPy.

Choose the continuation with G=X through r=0.52, letting the smooth
cutoff start just outside this radius. H=1. The two equal velocity
profiles have width 1. We evaluate the reflection geodesic at u=v=1/2.
The code evolves the mixed equations, without imposing the null
constraints after the initial line. As a separate check we integrate
the excess mass flux from the exact corner along two null segments.
"""
import math
import numpy as np

BASE = 0.5
RP = 0.52


def bump(z):
    """Smooth rise on (0,1/4), central plateau, then reflected fall."""
    t = np.clip(4 * np.minimum(z, 1-z), 1.e-10, 1-1.e-10)
    return (1 + np.tanh(0.5 * (1/(1-t) - 1/t))) / 2


def potential(phi, lam2):
    # W(j pi + phi) and its derivative. W'(j pi)=0.
    factor = 0.5 * lam2 * np.exp(-phi)
    s2 = np.sin(2*phi)
    sq = np.sin(phi)**2
    return factor * (2 + 2*sq + s2), factor * (s2 - 6*sq)


def background(d, v, lam):
    """Advance the quadratic background by v/2 from initial r=b+d."""
    angle = lam*v/2
    co, si = np.cos(angle), np.sin(angle)
    den = co + d*si/lam
    return BASE + (d*co - lam*si)/den, (d*d + lam*lam)/den**2


def integrate(values, step, axis, first):
    """Cumulative trapezoids from each characteristic's own starting point."""
    f = np.moveaxis(values, axis, -1)
    pairs = (f[..., 1:] + f[..., :-1]) * (0.5*step)
    if first is not None:
        # Only keep trapezoids whose two endpoints lie above the initial line.
        pairs *= first
    result = np.zeros_like(f)
    result[..., 1:] = np.cumsum(pairs, axis=-1)
    return np.moveaxis(result, -1, axis)


def linear_profile(n):
    """Independent limit calculation with psi = r Z at lambda=0.

    The mixed equation for psi is psi_sv = [(r-BASE)^3/(2r)] psi.
    Integrate over its past triangle or rectangle, adding the free wave.
    At s=infinity the derivative psi_v tends to BASE times the profile T.
    """
    z = np.linspace(0, 1, n+1)
    dv, d = 1/n, RP-BASE
    s, v = z[:, None]-1, z[None, :]
    valid = np.add.outer(np.arange(n+1), np.arange(n+1)) >= n
    first = valid[:, :-1]
    primitive = integrate(0.5*RP*bump(z), dv, 0, None)
    free = np.where(valid, primitive[None,:]-primitive[::-1,None], 0)
    gap = d/(1+d*(s+v)/2)
    kernel = gap**3/(2*(BASE+gap))
    wave = free.copy()
    for _ in range(6):
        correction = integrate(kernel*wave, dv, 0, first)
        wave = free + integrate(correction, dv, 1, first)
    entry = wave[-1,:]
    entry_v = 0.5*RP*bump(z) + correction[-1,:]

    # On the positive half-line use x=2(d-d0) with d0=d/(1+d s/2).
    # The Jacobian from s to x cancels two of the three powers of d0.
    d0 = d*(1-z[:,None])
    den = 1+d0*v/2
    kernel_x = d0/(2*den**3*(BASE+d0/den))
    wave = np.broadcast_to(entry, kernel_x.shape)
    for _ in range(6):
        correction = integrate(kernel_x*wave, 2*d/n, 0, None)
        wave = entry + integrate(correction, dv, 1, None)
    profile = (entry_v + correction[-1,:])/BASE
    return profile[n//2], integrate(profile**2, dv, 0, None)[n//2]


def solve_patch(r0, h, k, lam2, dx, dv, bottom, left_deriv, triangle=False):
    """Solve for Y=(r-r0,p,phi), Y_x, Y_v. Here k=dx/du and v is unchanged.

    bottom contains Y,Y_x at each lower entry, left_deriv is Y_v at
    each left entry. On the triangle both entries lie on x+v=0.
    """
    n = len(r0) - 1
    valid = np.add.outer(np.arange(n+1), np.arange(n+1)) >= n if triangle else None
    first = valid[:, :-1] if triangle else None  # symmetric between axes
    y0, a0 = (d[:, :, None] for d in bottom)
    b0 = left_deriv[:, None, :]
    y, a, b = (np.broadcast_to(f, (3, n+1, n+1)).copy() for f in (y0, a0, b0))
    hk = h/k
    rx0, rv0 = -hk/2, -h/2
    rr0 = rx0*rv0/r0
    # Subtract the exact background to resolve very small excess masses.
    rad0 = -rr0 + hk*((r0-BASE)*(3*r0-BASE)+lam2)/(4*r0)
    log0 = 2*rr0/r0 + hk*(r0 - .25 - lam2)/(2*r0*r0)
    for _ in range(32):
        r, om, phi = r0+y[0], hk*np.exp(y[1]), y[2]
        rx, rv = rx0+a[0], rv0+b[0]
        w, wp = potential(phi, lam2)
        rr = rx*rv/r
        source = np.array([
            -rr + om*((r-BASE)*(3*r-BASE)+w)/(4*r) - rad0,
            -a[2]*b[2] + 2*rr/r + om*(r - .25 - w)/(2*r*r) - log0,
            -(rx*b[2]+rv*a[2])/r - om*wp/(4*r*r)
        ])
        an = a0 + integrate(source, dv, 2, first)
        bn = b0 + integrate(source, dx, 1, first)
        yn = y0 + integrate(bn, dv, 2, first)
        err = max(np.max(np.abs(new-old)) for new, old in ((an,a),(bn,b),(yn,y)))
        y, a, b = yn, an, bn
        if err < 2.e-14:
            return y, a, b
    raise ArithmeticError("Characteristic iteration failed to converge")


def strip(j, eps, n):
    assert n % 2 == 0
    lam2 = 2*math.exp(-j*math.pi)
    lam = math.sqrt(lam2)
    z = np.linspace(0, 1, n+1)
    dv = 1/n
    d = RP-BASE
    # Left strip. First s=u+2 eta_b is in [-1,0], with s+v>=0.
    hplus = d*d + lam2
    speed = eps*bump(z)
    derivative = np.array([0*z, -RP*speed**2/(4*hplus), speed/2])
    zeros = np.zeros_like(derivative)
    r0, h = background(d, z[:, None]-1 + z[None, :], lam)
    y, a, b = solve_patch(r0, h, 1, lam2, dv, dv,
                          (zeros, derivative[:, ::-1]), derivative, triangle=True)

    # The remaining long interval 0 <= s <= 2 eta_b has exact length
    # 2d in x=2(RP-r0(s/2)). This keeps the two grid sizes independent of j.
    d0 = d*(1-z[:, None])
    r0, h = background(d0, z[None, :], lam)
    k = d0**2 + lam2
    y, a, b = solve_patch(r0, h, k, lam2, 2*d/n, dv, (zeros, zeros), b[:, -1, :])

    return y[:, -1, :], b[:, -1, :]


def square(j, eps, n, sign=1):
    """Integrate the common overlap with either relative sign."""
    trace, tangent = strip(j, eps, n)
    if sign == 1:
        incoming = tangent
    else:
        _, incoming = strip(j, -eps, n)
    lam2 = 2*math.exp(-j*math.pi)
    z = np.linspace(0, 1, n+1)
    r0, h = background(0, z[:, None]+z[None, :], math.sqrt(lam2))
    y, a, b = solve_patch(r0, h, 1, lam2, 1/n, 1/n, (trace, tangent), incoming)
    r, om = r0 + y[0], h*np.exp(y[1])
    ru, rv = a[0]-h/2, b[0]-h/2
    return r, om, ru, rv, y, a, b


def run(j, eps, n):
    dv = 1/n
    lam2 = 2*math.exp(-j*math.pi)
    r, om, ru, rv, y, a, b = square(j, eps, n)
    assert np.max(np.abs(y-y.transpose(0,2,1))) < 1.e-12
    assert np.all(r > 0) and np.all(ru < 0) and np.all(rv < 0)
    m = 0.5*r*(4*ru*rv/om - lam2 - (r-BASE)**2)
    timelike = 4*a[2]*b[2]/om

    # Independently accumulate the exact excess mass law on (0,0)->(z,0)->(z,z).
    w, _ = potential(y[2], lam2)
    mu = -r*r*rv*a[2]**2/om + 0.5*(w-lam2)*ru
    mv = -r*r*ru*b[2]**2/om + 0.5*(w-lam2)*rv
    mid = n//2
    path = (mu[:mid+1,0], mv[mid,:mid+1])
    flux = dv*sum(np.sum(q[1:-1])+0.5*(q[0]+q[-1]) for q in path)
    point = (mid, mid)
    bulk = m[point]
    assert min(timelike[point], bulk, flux) > 0
    return np.array([timelike[point], bulk, flux])


def main():
    t, i = linear_profile(384)
    assert np.allclose((t, i), linear_profile(192), rtol=1.e-7, atol=0)
    print(f"Limiting profile T(1/2)={t:.8g}, integral I(1/2)={i:.8g}.")
    print("Ratios compare the nonlinear evolution with the leading terms in (8) and (11).")
    print("j   epsilon    -grad^2     excess-m    grad-ratio   m-ratio    grid-err   flux-err")
    for j in (4, 6, 8, 10):
        lam = math.sqrt(2*math.exp(-j*math.pi))
        # The larger prefactor tests a change comparable to the initial
        # spherical mass. Use only the smaller lambda values for this case.
        samples = [lam, 0.25*math.sqrt(lam)] if j <= 8 else []
        if j >= 8:
            samples.append(5*math.sqrt(lam))
        for eps in samples:
            low, high = (run(j, eps, n) for n in (48, 96))
            grad, mass, flux = high
            grid = np.max(np.abs(low/high - 1))
            balance = abs(flux/mass - 1)
            g_ratio = grad / (4*t*t*eps**2/lam**2)
            m_ratio = mass / (BASE**2*eps**2*i + BASE**3*eps**4*i**2/(2*lam**2))
            print(f"{j} {eps:10.4g} {grad:11.5g} {mass:11.5g} {g_ratio:10.6f} "
                  f"{m_ratio:11.6f} {grid:10.2g} {balance:10.2g}")
            assert grid < 2.e-5 and balance < 1.e-5
            assert max(abs(g_ratio-1), abs(m_ratio-1)) < 0.06


if __name__ == "__main__":
    main()
