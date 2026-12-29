"""P55 second implementation. Solve on outgoing cones by spectral integration.
No expansion imposed on the evolved fields. Python 3 + NumPy and mpmath.
"""
import numpy as np
from numpy.polynomial import legendre as lg
from mpmath import mp

F = np.longdouble
T = F(12)
alpha, Q0 = F(1)/8, -F(1)/8
orders = np.arange(9, 14)
h = 2.**(-orders)
targets = (h[:, None]*[1, .5, .25]).flatten()


def spectral(nodes, pts, derivative=False):
    """Interpolate from nodes on [0,1], then take derivative or integral from 0."""
    n = len(nodes)
    mat = lg.legvander(2*nodes-1, n-1)
    c = np.linalg.inv(mat)
    coeff = 2*lg.legder(c) if derivative else lg.legint(c, lbnd=-1)/2
    return (lg.legvander(2*pts-1, len(coeff)-1) @ coeff).astype(F)


def calc(N, K, n, amp):
    z, weights = lg.leggauss(N)
    t = (z+1)/2
    weights = weights.astype(F) / weights.astype(F).sum()
    it = T*spectral(t, t)
    pi = np.arccos(F(-1))
    q = Q0 + amp*np.sin(pi*t)**2*np.sin(2*n*pi*t)
    qp = amp*pi/T*(np.sin(2*pi*t)*np.sin(2*n*pi*t)
                   + 2*n*np.sin(pi*t)**2*np.cos(2*n*pi*t))
    loss = qp**2/alpha
    m = 1-it@loss
    # Radial Legendre collocation. Use interior nodes only. No division by zero.
    y = (lg.leggauss(K)[0]+1)/2
    xmax = h[0]
    x = y*xmax
    dx = spectral(y, y, True)/xmax
    ix = spectral(y, y)*xmax
    interp = (lg.legvander(2*targets/xmax-1, K-1)
              @ np.linalg.inv(lg.legvander(2*y-1, K-1))).astype(F)
    psi = q[:, None]+Q0*x
    for j in range(20):
        w = psi + ((psi-q[:, None]) @ dx.T)*x
        beta = (-x*w*w/(2*alpha))@ix.T
        H1 = x*(-2*m[:, None] + (-np.expm1(2*beta)/x**2)@ix.T)
        # Integrate 2 psi_ux = -x (H w)_x by parts.
        integrand = w-q[:, None]+H1*w
        rhs = (integrand@ix.T - x*integrand)/2
        update = q[:, None]+Q0*x+it@rhs
        err = np.max(np.abs(update-psi))
        if err < 4.e-17:
            break
        psi = update
    assert err < 4.e-17, err
    sigma = (psi@interp.T)*targets
    gravity = beta@interp.T + np.log1p(H1@interp.T)/2
    est = []
    zvar = np.zeros_like(h, dtype=F)
    for j, sig in enumerate((sigma, np.log1p(sigma))):
        ell = sig+gravity
        # L_i - log(T/c) with each rest frequency divided out.
        l = np.log1p(weights@np.expm1(ell)).reshape(-1, 3)
        slopes = np.diff(l, axis=1)/np.diff(targets.reshape(-1,3), axis=1)
        est.append((slopes[:, 1]-slopes[:, 0])/(-.75*h))
        if j == 0:
            inst = (ell[:, 1::3]-ell[:, ::3])/(-.5*h)
            zvar = weights@((inst-weights@inst)**2)/2
    out = []
    for v in (*est, zvar):
        # Neville interpolation at zero on the two four-point subgrids.
        for i in (1,2,3):
            v = (2**i*v[1:]-v[:-1])/(2**i-1)
        out.append(v)
    return np.array(out), weights@(m*m), weights@loss*T, weights@((q-m-weights@(q-m))**2)/2


def check():
    for n, a in [(2, .025), (5, -.016)]:
        prev = None
        for N, K in ((48, 12), (96, 16), (192, 20)):
            control = calc(N, K, n, 0.)
            D, m2, loss, var = calc(N, K, n, a)
            corrected = D[:2]-control[0][:2] + (m2-1)
            # Integral of the squared envelope times the squared carrier, n>=2.
            truth = np.array([var, var-3*a*a/32, var])[:, None]
            obs = np.vstack([corrected, D[2]])
            diff = np.max(abs((obs-truth)/var))
            change = np.max(abs((obs-prev)/var)) if prev is not None else 0
            print(f'n={n} nodes={N}x{K} quiet={control[0][0,1]:.11f} loss={loss:.12g} '
                  f'mean_m2={m2:.12g} halfvar={var:.12g} exp={obs[0,1]:.12g} '
                  f'linear={obs[1,1]:.12g} link={obs[2,1]:.12g} '
                  f'max_error/target={diff:.3g} refinement={change:.3g}')
            assert abs(control[0][0,1]+1.125) < 1.e-6
            assert abs(loss/(a*a*(2*np.pi/T)**2*T*(3*n*n+1)/(16*alpha))-1)<1.e-6
            assert diff < .005 and change < .001 and np.max(abs(np.diff(obs,axis=1))) < .002*var
            prev = obs
    # Direct Schwarzschild control, no scalar.
    ds = np.log1p(-2*targets.astype(F)).reshape(-1, 3)/2
    v = np.diff(np.diff(ds,axis=1)/np.diff(targets.reshape(-1,3),axis=1),axis=1)[:,0]/(-.75*h)
    for k in (1,2,3):
        v = (2**k*v[1:]-v[:-1])/(2**k-1)
    print("Schwarzschild", v)
    assert np.max(abs(v+1)) < 1.e-6


def elastic():
    mp.dps = 130
    # Project the retarded delay density, not the radial sine transform.
    c, cs, R = mp.mpf(299792458), mp.mpf(5000), mp.mpf('.1')
    s = cs/c
    for n in (3, 7):
        k = n*mp.pi
        pref = -3*mp.mpf('1e-6')*mp.mpf('6.67430e-11')*10/c**2*mp.mpf('.01')/(k*cs)
        exact = pref*mp.sinc(k*s)*2*s*s/(1-s*s)
        for npts in (64,128):
            t,w = mp.gauss_quadrature(npts, "legendre")
            Q = pref*mp.fsum(wi*(3*s*s + (-1)**n*(1-3*s*s)*mp.cos(k*y))
                             *mp.cos(k*s*y) for y,wi in zip(t,w))/2
            # All 37 periods have the same integral. Opposite phases paired exactly.
            va = [mp.sin(mp.pi*y) for y in t]
            def count(x):
                return mp.fsum(wi*mp.cosh(x*Q*p) for wi,p in zip(w, va))/2
            ans = mp.log(count(mp.mpf('2.5'))/count(5))
            amp = -mp.mpf('2.5')*Q*mp.fsum(wi*p*p for wi,p in zip(w,va))
            print(n, npts, *[mp.nstr(x,14) for x in (Q,ans,amp)])
            assert abs(Q/exact-1)<1.e-6 and abs(ans/(-mp.mpf('4.6875')*exact**2)-1)<1.e-6
            assert abs(amp/(-mp.mpf('2.5')*exact)-1)<1.e-6
            assert abs(mp.fsum(wi*Q*p for wi,p in zip(w,va))) < mp.mpf('1e-105')
            assert abs(count(0)-1) < mp.mpf('1e-105')


if __name__ == '__main__':
    check()
    elastic()
