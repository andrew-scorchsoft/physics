"""P56 synthetic holdout. Independent implementation by OpenAI Codex.

This checks whether clock comparisons can distinguish two support protocols
in the same radiating exterior. Run with python fixed_test.py (NumPy).
"""
import numpy as np
from numpy.polynomial import chebyshev as cheb

alpha, T = 1/8, 2.
radius = np.array([1., 2., 4.])
eps = 2.**(-np.arange(7, 12))
nu = np.array([4.30e14, 9.192631770e9])
# Each strength has quiet, n=1 (+,-), n=3 (+,-).
strength = np.repeat(eps, 5)
m0 = 0.4*strength
Q0 = -alpha*m0
mode = np.tile([0., 1., 1., 3., 3.], 5)
sign = np.tile([0., 1., -1., 1., -1.], 5)


def dd(logs):
    x = 1/radius
    return (np.diff(np.diff(logs)/np.diff(x))/(x[-1]-x[0]))[..., 0]


def predictions(order):
    # Gaussian quadrature of the *frozen* integral, no PDE data.
    z, wt = np.polynomial.legendre.leggauss(order)
    t = T*(1+z)/2
    f = np.zeros((2, order+1, 3))
    for k, u in enumerate([*t, T]):
        s = u*(1+z)/2
        for j, n in enumerate([1, 3]):
            q = 0.10*np.sin(np.pi*s/T)**2*np.sin(2*np.pi*n*s/T)
            f[j, k] = 0.4/(2*radius)*(
                (u*wt*q/2) @ ((u-s[:, None])/2+radius)**-2)
    mean = (wt/2) @ f[:, :-1]
    K = dd(np.stack((mean, mean-radius*f[:, -1]/T)))
    C = np.outer([1., 3.], [5., 6.])*0.01/64
    return np.stack((C+K, C-K, C, K, C, C), axis=-1)


def integrate(nodes, steps):
    # x=1/r. Expand in Chebyshev polynomials on [0,9/8].
    width = 9/8
    z = -np.cos(np.linspace(0., np.pi, nodes))
    x = (z+1)*width/2
    eye = np.eye(nodes)
    coeff = np.linalg.inv(cheb.chebvander(z, nodes-1))
    D = cheb.chebvander(z, nodes-2) @ cheb.chebder(eye, scl=2/width) @ coeff
    I = cheb.chebvander(z, nodes) @ cheb.chebint(eye, lbnd=-1, scl=width/2) @ coeff
    I[0] = 0.

    def cone(u, state, observe=False):
        mass = state[:, :1]
        y = state[:, 1:]  # psi-Q
        a = np.pi*u/T
        B = 0.10*strength*sign*np.sin(2*mode*a)+0.03*strength**2*(sign != 0)
        Q = Q0+B*np.sin(a)**2
        news = np.pi/T*(B*np.sin(2*a)
                        + 0.20*strength*sign*mode*np.cos(2*mode*a)*np.sin(a)**2)
        psi = Q[:, None]+y
        yx = y @ D.T
        w = psi+x*yx
        beta = -(x*w*w) @ I.T/(2*alpha)
        integrand = np.empty_like(w)
        integrand[:, 0] = Q**2/(2*alpha)
        integrand[:, 1:] = -np.expm1(2*beta[:, 1:])/x[1:]**2
        h = x*(integrand @ I.T-2*mass)  # H-1
        g = h*w
        yu = (g @ I.T-x*g-x**2*yx)/2
        if not observe:
            return np.column_stack((-news**2/alpha, yu))

        def project(X):
            return cheb.chebvander(2*X/width-1, nodes-1) @ coeff

        # Solve log(xR) = x psi by Newton iteration; derivative (1-xw)/x.
        X = np.broadcast_to(1/radius, (len(Q), 3)).copy()
        fields = np.stack((psi, w, beta, h, yu+news[:, None]), axis=-1)
        logs = []
        for moving in (False, True):
            if moving:
                for _ in range(3):
                    p, W = np.moveaxis(project(X) @ fields[:, :, :2], -1, 0)
                    X -= X*(np.log(X*radius)-X*p)/(1-X*W)
                assert X.min() > 0 and X.max() < width
            p, W, b, H1, pu = np.moveaxis(project(X) @ fields, -1, 0)
            if moving:
                assert np.abs(np.log(X*radius)-X*p).max() < 1.e-14
            velocity = -pu/(1-X*W) if moving else 0.
            assert (1+H1+2*velocity).min() > 0
            logs.append(X*p+b+0.5*np.log1p(H1+2*velocity))
        return logs

    dt = T/steps
    state = np.column_stack((m0, (m0*Q0)[:, None]*x))
    rates = [cone(0., state, True)]
    for k in range(steps):
        u = k*dt
        a = cone(u, state)
        b = cone(u+dt/2, state+dt/2*a)
        c = cone(u+dt/2, state+dt/2*b)
        d = cone(u+dt, state+dt*c)
        state += dt/6*(a+2*b+2*c+d)
        rates.append(cone(u+dt, state, True))
    rates = np.asarray(rates)
    # Composite closed Newton-Cotes, nine samples per panel.
    assert steps % 8 == 0
    weights = np.zeros(steps+1)
    panel = np.array([989, 5888, -928, 10496, -4540, 10496, -928, 5888, 989])
    for i in range(0, steps, 8):
        weights[i:i+9] += panel*8/(28350*steps)
    assert abs(weights.sum()-1) < 1.e-14

    def average(v):
        return np.einsum("i,i...->...", weights, v)

    # Rival: an imposed periodic rate linear in q, with no metric changes.
    phase = np.pi*np.arange(steps+1)[:, None]/steps
    drive = 0.10*np.sin(phase)**2*np.sin(2*phase*mode)*strength*sign
    linear = dd(np.log1p(average(drive[:, :, None]/radius)))/strength**2
    print("Max |linear null| (square metres)", np.abs(linear).max())
    assert np.abs(linear).max() < 1.e-12

    # Carry the departure of the rate from 1 to avoid cancellation.
    # Common T/c cancels, and the two species are interchanged below.
    reduced = average(np.expm1(rates))
    outputs = []
    for gaps in (nu[[0, 1, 0]], nu[[1, 0, 1]]):
        counts = np.log1p((reduced*gaps)/gaps)
        Dall = dd(counts).reshape(2, 5, 5)
        change = (Dall[:, :, 1:]-Dall[:, :, :1])/eps[:, None]**2
        plus, minus = change[:, :, ::2], change[:, :, 1::2]
        link = ((rates[..., 1]-rates[..., 0])/(1/radius[1]-1/radius[0])
                / strength)
        estimate = average((link-average(link))**2).reshape(2, 5, 5)
        estimate *= np.array([0.5, 1.5])[:, None, None]
        outputs.append(np.stack((plus, minus, (plus+minus)/2, (plus-minus)/2,
                                 estimate[:, :, 1::2], estimate[:, :, 2::2]), axis=-1))
    return np.asarray(outputs)


def extrap(raw):
    # Lagrange interpolation at zero on epsilon = h*(8,4,2,1).
    coef = np.array([-1., 14., -56., 64.])/21.
    return np.stack([np.einsum('i,abicd->abcd', coef, raw[:, :, j:j+4])
                     for j in (0, 1)])


def main():
    np.set_printoptions(precision=12, linewidth=112)
    target = predictions(64)
    C = target[..., 2:3]
    print("Columns: +, -, even, odd, link+, link- (square metres)")
    print("Rows: A1 A3 B1 B3. Target\n", target.reshape(-1, 6))
    print("Quadrature change / C", np.max(abs(predictions(32)-target)/C))
    series = []
    for grid in [(16, 128), (16, 256), (24, 256), (24, 512), (32, 512)]:
        raw = integrate(*grid)
        lim = extrap(raw)
        series.append(raw)
        print("Grid", grid, "first, last windows")
        print(lim[:, 0].reshape(-1, 6))
        print("Max |error| / C", np.max(abs(lim-target)/C),
              "window spread / C", np.max(abs(lim[0]-lim[1])/C),
              "species spread / C", np.max(abs(lim[:, 0]-lim[:, 1])/C),
              "link vs even / C", np.max(abs(lim[..., 4:]-lim[..., 2:3])/C))
        if len(series) > 1:
            diff = series[-1]-series[-2]
            print("Max refinement / C (raw, limit)",
                  np.max(abs(diff)/C[:, None]), np.max(abs(extrap(diff))/C))
    for support, name in enumerate("AB"):
        for j, mode_number in enumerate([1, 3]):
            print(name, mode_number, "raw j=7..11")
            print(raw[0, support, :, j])
    for fine, coarse in zip(series[1:], series[:-1]):
        assert np.max(abs(fine-coarse)/C[:, None]) < 0.002
        assert np.max(abs(extrap(fine)-extrap(coarse))/C) < 0.002
    for data in series:
        lim = extrap(data)
        assert np.max(abs(lim[0]-lim[1])/C) < 0.005
        assert np.max(abs(lim-target)/C) < 0.01
        assert np.max(abs(lim[..., 4:]-lim[..., 2:3])/C) < 0.01


if __name__ == "__main__":
    main()
