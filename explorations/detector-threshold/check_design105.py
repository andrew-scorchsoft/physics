"""Design constants from the limiting sampling law. No inverse draws.
Run python check_design105.py with NumPy and SciPy. C=N/X² counts all
realisations, split equally across independent groups.
"""
import numpy as np
from scipy.special import roots_legendre, ndtri

lam = 1.259323972
Rstar = 5 + 2*np.sqrt(6)


def geometry(R):
    u = ((R-1)/(R+1))**2
    return 2*np.sqrt(R)*lam/(R+1), u, 1-u, 3-u, 1-u/2


def aperture(n, mode):
    if mode == 'Gauss':
        z, weights = roots_legendre(n)
        z /= 2
    else:
        z = (np.arange(n)+.5)/n - .5
        weights = np.ones(n)
    q = z*z
    weights *= np.exp(-4*np.log(.25-q)**2)
    weights /= weights.sum()
    return q, weights


def six(q, weights, tau):
    # Parameter order: a0, a2, p0, bM, long intercept, short intercept.
    rows, V = [], np.zeros((6, 6))
    for j, (R, d, start) in enumerate([(Rstar, 4, 0), (4., 2, 4)]):
        a, u, w, B, e = geometry(R)
        gains = np.stack([(4*q)**i for i in range(d)])
        G = (gains*weights) @ gains.T + tau**2*np.eye(d)
        s = slice(start, start+d)
        # Two independent groups for this pose, four groups overall.
        V[s,s] = 8*(G[0,0]*G + np.outer(G[:,0],G[0]))
        for k, g in enumerate(gains):
            m0, m1, m2 = (weights @ (g*q**i) for i in range(3))
            rows.append([-a*B*m2, 2*a*B*u*m1, 4*a*e*w*m1,
                         -16*k*R*m0/(R+1)**2, (j==0)*m0, (j==1)*m0])
    W = np.linalg.solve(np.array(rows).T, np.eye(6)[:,:2]).T
    assert np.allclose(W @ rows, np.eye(6)[:2], atol=1e-8)
    S = W @ np.linalg.cholesky(V)
    return S @ S.T


def scan(q, weights, tau):
    # Columns x0, x(sqrt(l)), x1, y0, y(sqrt(t)), homogeneous reference.
    a, u, w, B, e = geometry(4)
    mu = q @ weights
    l, v = .5, 1.
    t = e*(v+4*mu)-6*mu
    assert 0 < t < 1
    basis = np.eye(6)
    dl, dv, dy = (basis[1]-basis[0])/l, basis[2]-basis[0], (basis[4]-basis[3])/t
    W = np.stack([(dl-dv)/(B*(v-l)), (dy-e*dv)/(2*B*u)])/a
    # Check by integrating the aperture before taking any differences.
    f = []
    for d in [0, np.sqrt(l), 1]:
        Q = np.array([(np.sqrt(q)+d)**2, (np.sqrt(q)-d)**2])
        m1, m2 = Q.mean(0) @ weights, (Q**2).mean(0) @ weights
        square = m2 - 2*m1*mu + weights @ (q*q)
        f.append([-B*square, 0, 4*w*(m1+mu), 0])
    for d in [0, np.sqrt(t)]:
        Q = np.array([(np.sqrt(q)+d)**2, (np.sqrt(q)-d)**2])
        m1, m2 = Q.mean(0) @ weights, (Q**2).mean(0) @ weights
        f.append([-B*m2, 2*B*u*m1, 4*e*w*m1, 1])
    f.append([0.]*4)
    assert np.allclose(W @ (a*np.array(f)), np.eye(4)[:2], atol=1e-12)
    assert np.allclose(W.sum(1), 0)
    return 12*(1+tau*tau)**2 * W @ W.T, t


def decision(q, weights, tau):
    # Shape-independent lower bound for scalar, exact centred gain gap.
    a, u, _, B, _ = geometry(4)
    mu = q @ weights
    d2 = 1.11**2-.50**2
    k = (q-mu)/(.25-mu)
    assert mu < .125 and np.max(abs(k)) <= 1
    gaps = a*d2*np.array([.3461/16, 2*B*u*(weights @ (q*k))])
    variance = 4*(1+tau*tau)*np.array([2*(1+tau*tau), weights @ (k*k)+tau*tau])
    return gaps, 4*ndtri(.95)**2*variance/gaps**2


def calculate(n, mode, tau):
    q, weights = aperture(n, mode)
    V, t = scan(q, weights, tau)
    U = six(q, weights, tau)
    gaps, C = decision(q, weights, tau)
    return np.r_[q @ weights, t, gaps, C, V[0,0], V[0,1], V[1,1],
                 U[0,0], U[0,1], U[1,1]]


if __name__ == '__main__':
    for noise in [0., .01]:
        x = calculate(240, 'Gauss', noise)
        for n, mode in [(120, 'Gauss'), (32768, 'midpoint')]:
            y = calculate(n, mode, noise)
            np.testing.assert_allclose(x, y, rtol=2e-7, atol=1e-12)
        print('tau =', noise, 'mu,t =', x[:2])
        print('scalar gap floor and gain gap', x[2:4], 'C for 95%', x[4:6])
        for name, (a, b, d) in zip(['scan','six'], [x[6:9], x[9:]]):
            print(name, 'V00,V02,V22 =', a, b, d)
            print('SD coefficients', np.sqrt([a, d]),
                  'C for a2 half width 0.1 at 95%', ndtri(.975)**2*d/.1**2)
            print('maximum contrast SD for 0<=r<=2.25',
                  np.sqrt(max(d, d-4.5*b+2.25**2*a)))
        s0, s2 = np.sqrt(x[[6, 8]])
        print('scan C, simple 95% Figure 6 midpoint',
              (2*ndtri(.95)*s2/(1.11**2-.50**2))**2)
        print('scan C, simultaneous ratio bound at a0 >= 1',
              (ndtri(.9875)*(s2+2.35*s0)/.1)**2)


def fixed_shape(n, mode):
    """Actual scalar gap for a specified standard smooth bump, a0=1."""
    q, weights = aperture(n, mode)
    a, u, w, B, _ = geometry(4)
    if mode == 'Gauss':
        x, h = roots_legendre(n)
    else:
        x = 2*(np.arange(n)+.5)/n - 1
        h = np.full(n, 2/n)
    h *= .22
    f = np.exp(1-1/(1-x*x))
    g = f*(-2*x/(.22*(1-x*x)**2))
    energy = 2*h @ (g*g)
    rho2 = 2*h @ ((.22*x*g)**2)/energy
    p, m2 = 2*h @ (f*f)/energy, (h@f)**2/energy
    delta = 1.11**2 - .5**2
    return a*(-B*u*u*delta*(1.11**2+.5**2+6*rho2)
              +4*u*w*((1-1.5*u)*p*delta-(2-3*u)*2*(1.11-.5)*m2)
              +2*B*u*(q @ weights)*delta)


if __name__ == '__main__':
    g = fixed_shape(240, 'Gauss')
    assert abs(g-fixed_shape(32768, 'midpoint')) < 1e-10
    print('specific bump, scalar gap, C at tau=.01', g, 32*ndtri(.95)**2*(1+.01**2)**2/g**2)
