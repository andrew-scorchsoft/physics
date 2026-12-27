"""D101. Finite-cloud measurement search and a separately sampled continuum strategy."""
import numpy as np
from scipy.special import entr, ndtri, eval_legendre
from scipy.integrate import quad
from scipy.stats import qmc
from scipy.linalg import polar
from scipy.optimize import minimize


def axes(n):
    """One representative per unoriented axis. Fold the spin-two probabilities."""
    i = np.arange(n)
    z = (i + .5) / n
    phi = i * np.pi * (3 - np.sqrt(5))
    t = np.sqrt(1 - z*z)
    v = np.column_stack([t*np.cos(phi), t*np.sin(phi), z])
    x = np.clip((1 - v @ v.T) / 2, 0, 1)
    np.fill_diagonal(x, 0)
    p = density(z)
    return .5 - entr(x) - entr(1-x), p / p.sum()


def density(z):
    return 2.5 * (((1+z)/2)**4 + ((1-z)/2)**4)


def root(h):
    w, q = np.linalg.eigh(h)
    assert w.min() > -1e-9
    return (q * np.sqrt(w.clip(0))) @ q.conj().T


def cloud(g):
    h = np.diag(g).real / 2
    return np.exp(g - h[None, :] - h[:, None])


def optimise(g, p, m, r, complex_mode, extra_outcomes, seed):
    """Choose the modes numerically and update the measurement by polar steps."""
    n = len(p)
    x = root(g)
    rng = np.random.default_rng(seed)
    channels = 2 if complex_mode else 1
    def matrix(h):
        h = h.reshape(channels, n, m)
        return h[0] if channels == 1 else h[0] + 1j*h[1]

    def score(h, steps, check=False):
        z = x @ np.linalg.qr(matrix(h))[0]
        a = z @ z.conj().T
        b = root(cloud(a)) * np.sqrt(p)[:, None]
        lost = cloud(g-a)
        # U U* = I, so all accessible coherent overlaps are preserved.
        u = np.eye(n)
        if extra_outcomes:
            u = np.hstack([u, np.fft.fft(u)/np.sqrt(n)]) / np.sqrt(2)
        for i in range(steps+1):
            c = (b @ u).T
            d = c[:, :, None] * lost * c.conj()[:, None, :]
            w, v = np.linalg.eigh(d)
            if i == steps:
                break
            v = v[:, :, -r:]
            projectors = v @ v.conj().transpose(0, 2, 1)
            grad = np.einsum('yij,yj->iy', projectors*lost.conj(), c)
            u = polar(b.conj().T @ grad)[0]
        val = w[:, -r:].sum()
        if check:
            np.testing.assert_allclose(d.sum(0), np.sqrt(np.outer(p,p))*cloud(g),
                                       atol=2e-10)
            assert abs(w.sum() - 1) < 1e-10 and w.min() > -1e-10
            # Independent evaluation via the singular values of pure-state factors.
            s = np.linalg.svd(c[:, :, None]*root(lost), compute_uv=False)
            assert abs(val - (s[:, :r]**2).sum()) < 1e-10
        return -val

    h = rng.normal(size=(channels,n,m)).ravel()
    if m == n:
        return -score(h, 0, True)
    opt = minimize(score, h, args=(4,), method='L-BFGS-B',
                   options={'maxiter': 20, 'ftol': 1e-9})
    return -score(opt.x, 60, True)


def finite():
    for n in (8, 16):
        g, p = axes(n)
        for a in (2, 20, 200):
            d = np.sqrt(np.outer(p, p)) * cloud(a*g)
            for r in (1, 2):
                base = np.linalg.eigvalsh(d)[-r:].sum()
                tests = [(1, False, False), (1, True, True), (2, False, True)]
                vals = [optimise(a*g,p,m,r,cm,ex,17) for m,cm,ex in tests]
                print('N, a, r, none, real1, complex1, real2:', n,a,r,
                      *np.round([base]+vals, 6), flush=True)
        assert abs(optimise(g,p,n,1,False,True,11) - 1) < 1e-9


# Two real quadrupole coordinates l = sqrt(5a/4) z (x,y).
# In the single complex mode the coherent amplitude is (l_1 + i l_2)/sqrt(2).
# Only project onto the cap z >= .8. Keep the unconditional probabilities.
CAP = .8


def pair_weight(a, m, u, v, z):
    scale = np.sqrt(1.25*a)
    sigma = 1. if m == 1 else .5
    first = np.sqrt(1-z*z)
    l = scale*first*z
    dx, dy = sigma*(v-u)
    tx, ty = (l+dx)/scale, dy/scale
    q = tx*tx+ty*ty
    inside = q < CAP**2*(1-CAP**2)
    zp = np.sqrt(.5 + np.sqrt(.25-np.where(inside,q,0.)))
    # Stable chordal distance, even with a large band.
    dz = ((2*l*dx+dx*dx+dy*dy)/scale**2
          / ((z+zp)*(z*z+zp*zp-1)))  # z - zp
    x = ((dx/scale+first*dz)**2/zp**2 + (ty/zp)**2 + dz**2)/4
    x = np.where(inside,x,0.)
    h = entr(x) - (1-x)*np.log1p(-x)
    k = np.exp(-a*h + (dx*dx+dy*dy)/(2 if m == 2 else 4))
    if m == 1:
        k *= np.cos((u[0]*v[1]-u[1]*v[0])/2)
    assert k[inside].max() < 1 + 1e-9
    jac = z * (2*z*z-1) / (zp*(2*zp*zp-1))
    return (1-CAP)*np.sqrt(density(z)*density(zp)*jac)*k*inside


def sample(a, m, normals, z):
    u, v = -normals[:2], normals[2:]
    weight = pair_weight(a,m,u,v,z)
    # Degrees 0, <= 1, <= 2 of the two-dimensional Hermite basis.
    dot = (u*v).sum(axis=0)
    second = (dot**2-(u*u+v*v).sum(axis=0)+2)/2
    return np.array([weight.mean(), (weight*(1+dot)).mean(),
                     (weight*(1+dot+second)).mean()])


def radial_check(a, m, nz=16, nphi=32):
    """At moderate a integrate over all direction pairs, then average over y."""
    z, w = np.polynomial.legendre.leggauss(nz)
    z = CAP + (1+z)*(1-CAP)/2
    w *= (1-CAP)/2
    phi = np.arange(nphi)*2*np.pi/nphi
    scale = np.sqrt(1.25*a)
    rho = z*np.sqrt(1-z*z)*scale
    jac = scale**2*z*(2*z*z-1)
    # Plane density of a cap axis is p(z)/(2 pi jac).
    # Integrate a 2D Gaussian outcome at fixed pair.
    sigma = 1. if m == 1 else .5
    amp = w*np.sqrt(density(z)*jac)
    total = 0.
    for i in range(nz):
        dot = (z[i]*z[:,None] + np.sqrt((1-z[i]**2)*(1-z[:,None]**2))*np.cos(phi))
        x = np.clip((1-dot)/2, 0, 1)
        d2 = rho[i]**2 + rho[:,None]**2 - 2*rho[i]*rho[:,None]*np.cos(phi)
        k = np.exp(-a*(entr(x)+entr(1-x)) + d2/(2 if m == 2 else 4))
        # Midpoint of the pair plus isotropic normal noise sigma/sqrt(2).
        # For one complex mode integrate the residual phase under that Gaussian.
        phase = np.exp(-d2/16) if m == 1 else 1.
        total += amp[i]*(amp @ (k*phase*np.exp(-d2/(4*sigma**2))).mean(1))
    return total/(2*sigma**2)


def cells(a, m, k, t):
    # Square [-2,2]^2 in noise units about y with k^2 disjoint flat modes.
    # Draw a first axis and an outcome, then a second axis in the same cell.
    z = CAP+(1-CAP)*t[0]
    u = ndtri(t[1:3])
    inside = np.max(np.abs(u),axis=0) < 2
    v = -2 + 4*(np.floor((u+2)*k/4) + t[3:5])/k
    # Random azimuth of the first axis relative to the fixed square.
    c, s = np.cos(2*np.pi*t[5]), np.sin(2*np.pi*t[5])
    def rotate(x):
        return np.array([c*x[0]+s*x[1], c*x[1]-s*x[0]])
    w = pair_weight(a,m,rotate(u),rotate(v),z)
    return np.mean(w * inside * np.exp((u*u-v*v).sum(0)/4))


def cells_check(a,m,k):
    # Independently draw a uniform cell and two uniform points inside it.
    # Compute both axes explicitly. Use only when the small difference is resolved.
    t = qmc.Sobol(8,scramble=True,seed=103).random_base2(19).T
    z = CAP+(1-CAP)*t[0]
    phi = 2*np.pi*t[1]
    first = np.array([np.cos(phi)*np.sqrt(1-z*z), np.sin(phi)*np.sqrt(1-z*z), z])
    corner = np.floor(k*t[2:4])
    u = -2 + 4*(corner+t[4:6])/k
    v = -2 + 4*(corner+t[6:8])/k
    d = (1. if m == 1 else .5)*(v-u)
    xy = z*first[:2] + d/np.sqrt(1.25*a)
    theta = .5*np.arcsin(np.minimum(1.,2*np.linalg.norm(xy,axis=0)))
    zp = np.cos(theta)
    second = np.vstack([xy/zp,zp])
    x = ((first-second)**2).sum(axis=0)/4
    kpair = np.exp(-a*(entr(x)+entr(1-x)) + (d*d).sum(0)/(4 if m == 1 else 2))
    if m == 1:
        kpair *= np.cos((u[0]*v[1]-u[1]*v[0])/2)
    weight = 16/(2*np.pi) * np.exp(-(u*u+v*v).sum(0)/4)
    jac = z * (2*z*z-1) / np.maximum(.01,zp*(2*zp*zp-1))
    return (1-CAP)*np.mean(weight*kpair*(zp>CAP)*np.sqrt(density(z)*density(zp)*jac))


def continuum():
    coeff = quad(lambda x: (.5-entr(x)-entr(1-x))*eval_legendre(2,1-2*x),0,1)[0]
    assert abs(15*coeff - 1.25) < 1e-10
    for a in (20.,200.,1e4,1e8,1e16,1e32):
        for m in (1,2):
            trials = []
            for seed in range(4):
                t = qmc.Sobol(5,scramble=True,seed=seed).random_base2(17).T
                trials.append(sample(a,m,ndtri(t[1:]),CAP+(1-CAP)*t[0]))
            mean = np.mean(trials,0)
            err = np.std(trials,0,ddof=1)/2
            print('a, m, r=1/3/6, standard error:', a,m,
                  *np.round(mean,6), *np.round(err,6), flush=True)
            if a <= 200:
                check = radial_check(a,m,48,160)
                print('rank 1 deterministic check:', round(check, 7), flush=True)
                assert abs(check-mean[0]) < .001
            k = round(np.sqrt(np.log(a)))
            estimates = [cells(a,m,k,qmc.Sobol(6,scramble=True,seed=i).random_base2(17).T)
                         for i in range(4)]
            print('cell rank, mean, standard error:',k*k,
                  *np.round([np.mean(estimates),np.std(estimates,ddof=1)/2],6),flush=True)
            if a in (200.,1e8):
                check = cells_check(a,m,k)
                print('uniform-cell check:',round(check,7),flush=True)
                assert abs(check-np.mean(estimates)) < .001


if __name__ == '__main__':
    continuum()
    finite()
