"""D170. Smooth weak gravitational lens. Run with NumPy and SciPy."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre, beta, gamma
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq

K, D = .001, .01
LO, HI = .06, .30
SHAPES = [(0, 2., 1e-9), (8, .1, 1e-6)]


def rule(n):
    u, w = roots_legendre(n)
    return (u+1)/2, w/2

def star(order):
    u, wt = rule(order)
    def moments(y):
        limit = np.sqrt(np.expm1(2*K*np.maximum(0., y))/K)
        v = limit[..., None]*u
        gamma = np.sqrt(1+K*v*v)
        t = np.maximum(-np.expm1(.5*np.log1p(K*v*v)-K*np.asarray(y)[...,None])/K, 1e-8)
        f = np.expm1(K*t)*np.exp(-D/t)/K
        w = 4*np.pi*limit[...,None]*v*v*f*wt
        return np.sum(w*gamma, axis=-1), np.sum(w*v*v/gamma, axis=-1)/3

    def rhs(r, a):
        y, m = a
        if r == 0:
            return [0., 0.]
        rho, p = moments(y)
        return [-(m+4*np.pi*K*r**3*p)/(r*(r-2*K*m)), 4*np.pi*r*r*rho]

    s = solve_ivp(rhs, [0., 3.], [1., 0.], method="DOP853", rtol=3e-14,
                  atol=2e-16, dense_output=True, max_step=.003)
    assert s.success
    r0 = brentq(lambda r: s.sol(r)[0], .1, 3.)
    m0 = K*s.sol(r0)[1]
    e0 = np.sqrt(1-2*m0/r0)
    return s.sol, moments, e0, r0, m0


def optical(x, order, shape):
    """Inverse Abel integral and derivative in squared optical radius."""
    power, steep, _ = shape
    v, w = rule(order)
    x = np.asarray(x)[...,None]
    a = np.sqrt(np.maximum(0., LO**2-x))
    b = np.sqrt(np.maximum(0., HI**2-x))
    t = x+(a+(b-a)*v)**2
    k = 2/(HI**2-LO**2)
    z = k*(t-LO**2)-1
    d = np.maximum(1-z*z, 1e-6)
    g = (d**power)*np.exp(-steep*z*z/d)/HI
    p = -2*z*k*(steep/d**2+power/d)
    pp = -2*k*k*(steep*(1+3*z*z)/d**3+power*(1+z*z)/d**2)
    h = -2*(b-a)*w*g/np.pi
    return (h*p).sum(-1), (h*(p*p+pp)).sum(-1)

def target(r, seed, order, shape):
    """Work per unit epsilon. Compute analytic derivatives in a = r^2."""
    eps = shape[2]
    s, moments, e0, *_ = seed
    a = r*r
    Y, m = s(r)
    N = e0*np.exp(-K*Y)
    D0, P0 = moments(Y)
    y = K*m/r
    l = 1-2*y
    q = (y+4*np.pi*a*K*K*P0)/l
    ya = (4*np.pi*K*D0-y/a)/2
    qa = ((1+2*q)*ya+4*np.pi*K*(K*P0-q*(D0+K*P0)/2))/l
    X = a/N**2
    h,hx = optical(X,order,shape)
    Z = h*(1-q)*np.sqrt(l)/N**2
    Za = hx*(1-q)**2*np.sqrt(l)/N**4 - Z*(qa/(1-q)+ya/l+q/a)
    z = eps*K*K*a*Z
    za = eps*K*K*(Z+a*Za)
    j = l*Z*(1+z/2)/(1+z)**2
    ja = (-2*ya*Z+l*Za)*(1+z/2)/(1+z)**2-l*Z*(1.5+.5*z)*za/(1+z)**3
    den = K*(3*j+2*a*ja)/(4*np.pi)
    pr = -(1+2*q)*j/(4*np.pi)
    anis = -(2*qa*j+(1+2*q)*ja)/(4*np.pi)+(q/(2*a))*(den/K+pr)
    W = np.array([pr-a*anis, anis])
    F = np.stack([W[i]*N**(2*i+4)/(np.pi*beta(1.5,i+1)) for i in (0,1)])
    x = (e0*np.exp(-K))**2*np.expm1(2*K*(1-Y))/K
    return x, F, np.array([den, pr, pr+a*anis]), q, j, N

def grid_star(seed, n):
    s, _, e0, *_ = seed
    r = np.linspace(0,.34,4*n+1)
    x = (e0*np.exp(-K))**2*np.expm1(2*K*(1-s(r)[0]))/K
    x1 = x[-1]
    xx = np.linspace(0,x1,n+1)
    aa = make_interp_spline(x,r*r,k=5)(xx)
    aa[0] = 1e-6  # placeholder. Use smooth extrapolation at zero below.
    return np.sqrt(aa), xx


def bdf(n, alpha):
    # BDF6 generating series, then raise to a fractional power.
    p = np.polynomial.Polynomial([1., -1.])
    b = sum(p**k/k for k in range(1,7)).coef
    c = np.zeros(n)
    c[0] = b[0]**alpha
    for k in range(1,n):
        j = np.arange(1,min(k,6)+1)
        c[k] = np.sum(b[j]*c[k-j]*(j*(1+alpha)-k))/(b[0]*k)
    return c

def recover(z, F, e, filtered=True):
    """Right fractional derivative by backwards convolution quadrature."""
    n = len(z)-1
    weights = bdf(n+1, -.5)
    p = np.polynomial.Polynomial([1., -1.])
    b = sum(p**(k-1)/k for k in range(1,7)).coef
    # Low-pass filter with symbol 1-(1-cos(theta/2)^8)^6.
    B = np.polynomial.Polynomial([1.,1.])**8/256
    A = np.polynomial.Polynomial([0.]*4+[1.])
    weight = (A**6-(A-B)**6).coef
    co = []
    for j in range(2):
        alpha = 2.5+j
        # Difference before convolution to avoid round-off in the zero sum.
        u = F[j,::-1].astype(np.longdouble)
        for _ in range(j+3):
            u = np.convolve(np.diff(u,prepend=0),b)[:n+1]
        g = np.convolve(u,weights)[:n+1][::-1]/(gamma(alpha)*z[1]**alpha)
        if filtered:
            smooth = np.convolve(g, weight, mode='same')
            g[24:] = smooth[24:]
        co.append(e*g)
    return make_interp_spline(z,np.array(co).T,k=5)


def invert(seed, n, order, shape, filtered=True):
    r,z = grid_star(seed,n)
    x,F,*_ = target(r,seed,order,shape)
    F[:,0] = make_interp_spline(x[1:10],F[:,1:10],axis=1,k=7)(0.)
    e = np.sqrt((seed[2]*np.exp(-K))**2+K*z)
    return recover(z, F, e, filtered)



def spline_inverse(seed, n, shape, degree=11):
    """Differentiate a local polynomial spline before the right Abel integral."""
    r,z = grid_star(seed,n)
    x,F,*_ = target(r,seed,384,shape)
    F[:,0] = make_interp_spline(x[1:10],F[:,1:10],axis=1,k=7)(0.)
    v,wt = rule(degree)
    E = np.sqrt((seed[2]*np.exp(-K))**2+K*z)
    coeff = []
    for j in range(2):
        d = make_interp_spline(z,F[j],k=degree).derivative(j+3)
        g = []
        for i,zi in enumerate(z):
            edges = np.sqrt(z[i:]-zi)
            u = edges[:-1,None]+np.diff(edges)[:,None]*v
            g.append(np.sum(2*d(zi+u*u)*wt*np.diff(edges)[:,None]))
        coeff.append(E*(-1)**(j+3)*np.array(g)/(np.sqrt(np.pi)*gamma(j+2.5)))
    return make_interp_spline(z,np.array(coeff).T,k=7)


def velocities(r, x, N, sol):
    """Forward moments via velocity cubature, with breaks at spline knots."""
    v, wt = rule(8)
    # Integrate both hemispheres. The angular dependence is at most quartic.
    mu, weights = rule(4)
    angle = np.array([np.ones_like(mu),mu**2,(1-mu**2)/2])
    c = (angle*weights) @ np.stack([np.ones_like(mu),1-mu**2]).T
    out = []
    for k,xi in enumerate(x):
        node = np.r_[xi,sol.t[sol.t>xi]]
        edg = np.sqrt(node-xi)/N[k]
        u = edg[:-1,None]+np.diff(edg)[:,None]*v
        gam = np.sqrt(1+K*u*u)
        z = xi+(N[k]*u)**2
        f,g = sol(z).transpose(2,0,1)
        g = g*r[k]**2*u*u
        weight = 4*np.pi*u*u*np.diff(edg)[:,None]*wt
        ff = np.sum(weight*(c[0,0]*f+c[0,1]*g)*gam)
        pp = np.sum(weight*u*u/gam*(c[1,0]*f+c[1,1]*g))
        tt = np.sum(weight*u*u/gam*(c[2,0]*f+c[2,1]*g))
        out.append([ff,pp,tt])
    return np.array(out).T


def positivity(seed, sol, shape):
    """Minimum F/F0 and F_E/F0_E on a grid. Both are affine in L."""
    r = np.linspace(.0001,.34,257)
    x, _, _, _, _, N = target(r,seed,192,shape)
    z = np.linspace(0,sol.t[-1],16385)
    g0,g1 = sol(z).T
    gp0,gp1 = sol(z,nu=1).T
    E = np.sqrt((seed[2]*np.exp(-K))**2+K*z)
    t = (1-E/seed[2])/K
    b = np.exp(-D/t)*np.expm1(K*t)/K
    bp = -np.exp(-D/t)*(np.exp(K*t)+np.expm1(K*t)*D/(K*t*t))/(2*seed[2]*E)
    maxL = np.max((z[:,None]-x)*r*r/N**2,axis=1).clip(min=0)
    fmin = min((g0/b).min(), ((g0+maxL*g1)/b).min())
    pmin = min((gp0/bp).min(), ((gp0+maxL*gp1)/bp).min())
    return 1+shape[2]*np.array([fmin,pmin])


def verify(seed, order, sol, shape):
    r = np.linspace(.001,.33,103)
    x, _, mom, q, j, N = target(r,seed,order,shape)
    fields = velocities(r, x, N, sol)
    errs = np.max(abs(fields-mom),axis=1)
    # The radial constraint determines q from the measured velocity moments.
    qres = np.max(abs(((1+2*q)*j+4*np.pi*fields[1])*r*r))
    # An isotropic correction would give zero transverse minus radial pressure.
    # Even if a one-term inverse hits p_r, it predicts that same p_t.
    assert np.max(abs(fields[1]-mom[2])) > 3
    assert np.all(j[r>HI] == 0) and np.all(mom[:,r>HI] == 0)
    return errs, qres, positivity(seed,sol,shape)


def manufactured():
    # Exact transforms of g_j/E = (1-z)^8 on [0,1].
    z = np.linspace(0.,1.,513)
    F = np.array([beta(alpha,9)*(1-z)**(8+alpha) for alpha in (2.5,3.5)])
    errs = np.max(abs(recover(z,F,1.)(z)-(1-z[:,None])**8),axis=0)
    print("Manufactured errors",errs)
    assert max(errs)<1e-3


def main():
    manufactured()
    for order in (128,256):
        seed = star(order)
        s, moments, e0, rs, mass = seed
        assert abs(s(rs)[0]) < 1e-11
        assert abs(e0**2+2*mass/rs-1)<1e-14
        print("Seed",order,"surface, mass, cutoff",rs,mass,e0)
    for shape in SHAPES:
        radius = brentq(lambda r: r*np.exp(K*s(r)[0])/e0-.04,0.,.1)
        r = np.array([radius])
        _, _, _, q, j, N = target(r,seed,384,shape)
        dy = shape[2]*K**2*j*r*r
        print("Profile",shape,"r, q, delta(m/r), delta(m/m_c)",
              r[0],q[0],dy[0],(dy*(1+2*q)/q)[0])
        assert dy[0]<0
        for n in (1024,2048,4096):
            sol = invert(seed,n,256,shape)
            errs,qres,signs = verify(seed,384,sol,shape)
            print(n,"moment errors",errs,"q residual",qres,"min ratios",signs)
            assert min(signs)>.2
        assert errs[0]<1e-5 and max(errs[1:])<1e-7 and qres<1e-7
        sp = spline_inverse(seed,1024,shape)
        err2,res2,test2 = verify(seed,384,sp,shape)
        print("Spline errors", err2, "q residual", res2, "min ratios", test2)
        assert max(err2)<1e-6 and max(abs(signs-test2))<.005
        if shape == SHAPES[1]:
            raw = invert(seed,n,256,shape,filtered=False)
            print("Unfiltered fine grid ratios",positivity(seed,raw,shape))
        large = (*shape[:2],1e-4)
        signed = invert(seed,2048,256,large)
        bad = positivity(seed,signed,large)
        print("Excess amplitude ratios",bad)
        assert bad[0]<0 and bad[1]<0


if __name__=="__main__":
    main()
