"""Independent P56 replay with Gauss collocation in both coordinates.
Time panels use Picard iteration on the integrated characteristic equations.
No weak-field expansion in the evolution. Run with OPENBLAS_NUM_THREADS=1.
"""
import numpy as np
from numpy.polynomial import legendre as L
from functools import lru_cache
from scipy.integrate import quad

alpha = 1/8
radii = np.array([1., 2., 4.])
xmax = 1.1
weights = np.array([1., -3., 2.])*8/3
eps = 2.**-np.arange(7,12)
T = 2.


def integrate(nodes, pts, derivative=False):
    C = np.linalg.inv(L.legvander(2*nodes-1, len(nodes)-1))
    B = 2*L.legder(C) if derivative else L.legint(C, lbnd=-1)/2
    return L.legvander(2*pts-1, len(B)-1) @ B


@lru_cache(None)
def grid(k, panels):
    x = (L.leggauss(k)[0]+1)/2
    diff = integrate(x,x,True).T/xmax
    ir = integrate(x,x).T*xmax
    a,b = L.leggauss(6)
    t = (a+1)/2
    dt = T/panels
    it = dt*integrate(t,t)
    # Inverse signed derivative of Legendre polynomial at each node.
    bary = (-1.)**np.arange(k)*np.sqrt(x*(1-x)*L.leggauss(k)[1])
    return x*xmax,diff,ir,t*dt,b*dt/2,it,bary


def run(n, sign, eps0, k, panels):
    x,diff,ir,ts,wt,it,bary = grid(k,panels)
    m = .4*eps0
    q0 = -alpha*m
    # d = psi - Q. It starts at second weak order.
    initial = m*q0*x
    integrals = np.zeros((2,5))
    for panel in range(panels):
        u = ts + panel*T/panels
        t = np.pi*u/T
        v = .1*eps0*sign
        v2 = .03*eps0**2*abs(sign)
        q = q0+np.sin(t)**2*(v*np.sin(2*n*t)+v2)
        qu = np.pi/T*(np.sin(2*t)*(v*np.sin(2*n*t)+v2)
                      + np.sin(t)**2*(2*n*v*np.cos(2*n*t)))
        flux = qu**2/alpha
        masses = m-it@flux
        m -= wt@flux
        d = np.tile(initial, (len(ts),1))
        for _ in range(42):
            w1 = d + x*(d@diff)
            w = q[:,None]+w1
            beta = (-x*w*w/(2*alpha))@ir
            H1 = x*(-2*masses[:,None]+(-np.expm1(2*beta)/x**2)@ir)
            F = w1 + w*H1
            du = .5*(F@ir - x*F)
            updated = initial+it@du
            if np.max(np.abs(updated-d)) < 5e-15*eps0**2:
                break
            d = updated
        else:
            raise ArithmeticError('time iteration did not resolve')
        initial = initial+wt@du
        for support in (0,1):
            p = np.tile(1/radii, (len(ts),1))
            for j in range(10):
                mat = bary/(p[:,:,None]-x)
                mat /= mat.sum(axis=2,keepdims=True)

                def at(f):
                    return np.einsum("ijk,ik->ij",mat,f)

                sigma = p*(q[:,None]+at(d))
                if not support:
                    break
                up = np.exp(sigma)/radii
                if np.max(np.abs(up-p))<1e-15:
                    break
                p = up
            else:
                raise ArithmeticError('radius did not resolve')
            speed = -support*(qu[:,None]+at(du))/(1-p*at(w))
            shift = at(H1)+2*speed
            assert shift.min()>-1 and p.max()<xmax
            ln = sigma+at(beta)+.5*np.log1p(shift)
            short = (ln[:,1]-ln[:,0])/(-.5*eps0)
            integrals[support] += wt@np.column_stack((np.expm1(ln),short,short**2))/T
    log = np.log1p(integrals[:,:3])
    link = (integrals[:,4]-integrals[:,3]**2)/2*np.array([1,3])
    return log, link


def prediction(n):
    # Exchange the gate and history integrals, integrate the former in closed form.
    def kernel(s, r, moving):
        z = r+(T-s)/2
        return (.4/(2*r*T)*(.1*np.sin(np.pi*s/T)**2*np.sin(2*np.pi*n*s/T))
                *(2/r-2/z-moving*r/z**2))
    K = np.array([weights @ [quad(kernel,0,T,args=(r,j),epsabs=2e-16)[0]
                            for r in radii] for j in (0,1)])
    C = (5 if n==1 else 6)*.01/64*np.array([1,3])
    return C,K


def extrapolate(a):
    for n in (1,2,3):
        a = (2**n*a[1:]-a[:-1])/(2**n-1)
    return a


if __name__ == "__main__":
    np.set_printoptions(precision=12)
    for n in (1,3):
        C,K = prediction(n)
        target = np.array([C+K,C-K,C,K,C,C])
        print("n",n,"C",C,"K",K)
        last = None
        for k,panels in ((16,128),(24,256)):
            table = []
            for e in eps:
                base,_ = run(n,0,e,k,panels)
                plus,lp = run(n,1,e,k,panels)
                minus,lm = run(n,-1,e,k,panels)
                p,b = [(val-base)@weights/e**2 for val in (plus,minus)]
                table.append([p,b,(p+b)/2,(p-b)/2,lp,lm])
                print("  eps", e, "even",table[-1][2], "odd",table[-1][3])
            ext = extrapolate(np.array(table))
            err = np.max(np.abs((ext-target)/C))
            gap = np.max(np.abs((ext[0]-ext[1])/C))
            change = (0. if last is None else np.max(abs(ext-last)/C))
            print(k,panels,"last even/odd",ext[1,2:4],"errors",err,gap,change)
            assert err<.01 and gap<.005 and change<.002
            last = ext
