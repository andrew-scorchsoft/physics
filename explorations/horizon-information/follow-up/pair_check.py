"""D84 exact warped example. D82 unscaled horizon pulses and exact local coefficients."""
import numpy as np
from scipy.integrate import trapezoid, cumulative_trapezoid as trap
from scipy.interpolate import RectBivariateSpline
from scipy.special import lambertw
import sympy as S


def warped():
    u, v = S.symbols('u v')
    K, q = S.Rational(1,2), S.Rational(1,8)
    w = K*q/2
    H = q/(1-w*u*v)**2    # g_uv = -H
    # Direct base curvature from the two nonzero connection coefficients.
    assert S.cancel(S.diff(S.log(H), u, v) - K*H) == 0
    for C in (0, 1):
        R = (1+w*u*v+(C-K)*u/2-q*v)/(1-w*u*v)
        Ru,Rv = R.diff(u),R.diff(v)
        for x in [u,v]:
            assert S.cancel(R.diff(x,2)-H.diff(x)*R.diff(x)/H) == 0
        assert S.cancel(R.diff(u,v) - K*H*R) == 0
        assert S.cancel(K*R**2 - 2*Ru*Rv/H - C) == 0
        angular = 1 + 2*(Ru*Rv + R*R.diff(u,v))/H
        assert S.cancel(angular - 3*K*R**2 - (1-C)) == 0
        assert R.subs(u,0) == 1 - q*v
        assert Ru.subs({u:0,v:0}) == (C-K)/2
        assert Rv.subs({u:0,v:0}) == -q
    print('D84: both Hessians, base curvature, angular Ricci, gradient norms, sheet and signs verified')


def radial(r0, x, v):
    # x=exp((u-u_target)/2) maps the horizon to 0.
    return 1+lambertw((r0-1)*np.exp(r0-1+v/2)*x).real


def pulses(r0, n):
    x,v = np.linspace(0,1,n+1),np.linspace(-1,0,2*n+1)
    r = radial(r0, x[:,None], v[None,:])
    k = (1-r)/(2*r*r)
    kx = np.zeros_like(k)
    kx[1:,:] = 2*k[1:,:]/x[1:,None]
    kx[0,:] = (1-r0)*np.exp(r0-1+v/2)
    # Early pulse is smooth and unit integral, late profile reaches 1 by v=-1/16.
    def flat(t):
        return np.exp(-1/np.maximum(t,1e-20))
    E = flat(2*(v+1))*flat(-1-2*v)
    E /= trapezoid(E,v)
    t = 16*(v+1/8)
    L = flat(t)/(flat(t)+flat(1-t))
    for initial in (E,L):
        X = np.broadcast_to(initial,k.shape)
        for _ in range(25):
            Y = trap(k*X, v, axis=1, initial=0)
            upd = initial+trap(kx*Y, x, axis=0, initial=0)
            if np.max(np.abs(upd-X))<1e-13:
                break
            X = upd
        else:
            raise RuntimeError('transport iteration')
        yield (RectBivariateSpline(x,v,X/r),RectBivariateSpline(x,v,Y/r))


def response(r0, h, functions, n=64):
    # Use exact G28 radius transport, first in u then in v, with M_uu=M_vv=0.
    t = np.linspace(-h,0,n+1)
    x = np.exp(t/2)
    r = radial(r0,x[:,None],t[None,:])
    V = (1-1/r)/(4*r**3)
    a = (r[:,-1]-r0)*2/(1-1/r0)
    b = -trap((V[:,-1]*a)[::-1], t, initial=0)[::-1]
    Qv = (r-r[:,[-1]])*2/(1-1/r[:,[-1]])
    Qu = a[:,None]+b[:,None]*Qv
    def row(X,Y):
        # Integrate physical gradients on each past edge from the common corner.
        A = trap(Y(x,-h)[:,0],t,initial=0)
        B = trap(X(x[0],t)[0],t,initial=0)
        def predict(Q):
            data = (A*Q[:,0])[:,None]+(B*Q[0,:])[None,:]
            z = data
            for _ in range(10):
                z = data+trap(trap(V*z,t,axis=0,initial=0),t,axis=1,initial=0)
            return z[-1,-1]
        return [predict(Qu),predict(Qv)]
    return np.array([row(*pair) for pair in functions])


def probes(r0,n):
    funcs = list(pulses(r0,n))
    G = np.array([[d.ev(1.,0.) for d in pair] for pair in funcs])
    smallest = lambda m: np.linalg.svd(m,compute_uv=False)[-1]
    print(f'D82: r={r0:.2f}, nx={n}, nv={2*n}, gradient singular value {smallest(G):.9f}')
    print('         h       s_min(L)/h^2       max|L/h^2+G|')
    last = np.inf
    for h in 2.**(-np.arange(5,11)):
        m = response(r0,h,funcs)/h**2
        err = np.max(np.abs(m+G))
        print(f'{h:10.7f} {smallest(m):18.9f} {err:18.9g}')
        assert err < last*0.65 and smallest(m) > 0.8*smallest(G)>0
        last = err


if __name__ == '__main__':
    warped()
    for target in (0.55,0.75,0.90):
        for resolution in (160,320):
            probes(target,resolution)
