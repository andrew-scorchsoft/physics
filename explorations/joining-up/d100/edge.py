"""D100 attack. One-dimensional periodic spectral cutoff and independent line kernel."""
import numpy as np
from scipy.special import k0
from scipy.integrate import quad
from scipy.fft import fft, ifft, fftfreq
from scipy.special import expit

def bump(x):
    return np.exp(1-1/np.maximum(1e-12, 1-x*x))

def compare(dx, R, smooth=True, long_tail=False):
    x = np.arange(-64,64,dx)
    w = np.hypot(1, 2*np.pi*fftfreq(len(x),dx))
    g = (1+x*x)**-1.5 if long_tail else bump(x)
    def times(v,p):
        return ifft(fft(v)*w**p).real
    dot = lambda a,b: dx*np.dot(a,b)
    g /= np.sqrt(dot(g,times(g,-1)))
    h = times(g,-1)
    y = R-np.abs(x)
    if smooth:
        z = np.clip(y,1e-12,1-1e-12)
        chi = expit(1/(1-z)-1/z)
    else:
        chi = (y>0).astype(float)
    G,H = chi*g,chi*h
    norm = np.sqrt(dot(G,H))
    q,p = times(G,-.5)/norm,times(H,.5)/norm
    creation = (q-p)/2
    dark = dot(creation,creation)
    energy = dot(creation,times(creation,1))
    # Remote field with a translated copy of the central bump.
    u = bump(x-R-1.5)
    u /= np.sqrt(dot(u,times(u,-1)))
    corr = dot(u,h)
    return np.array([dark,energy,corr])

def line_check(R):
    def integrate(offset):
        def outer(y):
            def inner(x):
                return bump(x)*k0(abs(x-y-offset))
            points = [y+offset] if offset==0 else []
            return bump(y)*quad(inner,-1,1,points=points,epsabs=1e-13)[0]
        return quad(outer,-1,1,epsabs=1e-12)[0]
    return integrate(R+1.5)/integrate(0)

if __name__ == '__main__':
    print('dx then dark, energy, remote amplitude. Hard then smooth at R=2')
    for b in (4,6,8,10,12):
        dx = 2.**-b
        print(dx, compare(dx,2,False),compare(dx,2))
    print('R then smooth, remote check, long tail')
    for R in [2,4,6,8,10,12]:
        val = compare(1/128,R)
        other = line_check(R)
        assert abs(val[2]/other-1)<1e-6
        print(R, val, other, compare(1/128,R,True,True))
