"""D247 numerical replay. The proof and all-mass bounds are in APERTURE.md.

Python, NumPy, SciPy. No observations, random numbers or optimisation grids.
Compare Fourier quadrature with a radial boundary-value calculation.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import iv, kv, jv, roots_legendre

R, L = 8., 1.e4
B = 512/(567*np.pi)
# Fixed Gauss rule in small panels for the Hankel integrals.
v, w = roots_legendre(16)
u = (np.arange(800)[:, None] + (v+1)/2).ravel()
du = np.tile(w/2, 800)
p = 640*du*jv(3, u)**2/u**5
Y = (u/R)**2
# J_3 is bounded in modulus by one. At u>800 omitted probability
# <=160/800**4. This does not bound finite-panel quadrature error.
assert abs(p.sum()-1) < 1.e-9
assert abs(p @ np.sqrt(Y)-B) < 1.e-9

def sinc(x):
    return np.sinc(x/np.pi)

def steady(t):
    return p @ (Y/(Y+t))

def radial(t):
    """Regular polynomial + I0 inside, decaying K0 outside."""
    m = np.sqrt(t)
    z = m*R

    def particular(x):
        # x=r/R. Delta f=(-8+16*x*x)/R^2, Delta^2 f=64/R^4.
        return (1-x*x)**2/t + (-8+16*x*x)/(R**2*t**2) + 64/(R**4*t**3)

    beta = z*kv(1, z)/kv(0, z)
    A = -(32/(R**2*t**2) + beta*particular(1))/(z*iv(1,z)+beta*iv(0,z))
    x = (v+1)/2
    return 1 - 5*t*(w @ (x*(1-x*x)**2*(particular(x)+A*iv(0,z*x))))

def pulse(t, d):
    return (1+d)*sinc(np.sqrt(t)/2)**2*sinc((1+d)*np.sqrt(t))

def pulse_boxes(t, d):
    lag = 1+d+(v[:,None]-v[None,:])/2
    return w @ np.sin(np.sqrt(t)*lag) @ w / (4*np.sqrt(t))

def solve(d, e, static, gate):
    ratio = (B+e)/(1-e)
    t = brentq(lambda t: static(t) - ratio*gate(t,d), .05, .5)
    return t, (1-e)/gate(t,d)

if __name__ == "__main__":
    print(" delay  error      m         W       lambda     C")
    for d, e in [(0, 0), (.01, .01), (.05, .01)]:
        t, mass = solve(d,e,steady,pulse)
        other = solve(d,e,radial,pulse_boxes)
        assert np.max(np.abs(np.array(other)-[t,mass])) < 1.e-8
        # Bound the ignored oscillatory factor at every t >= .05.
        # Even the kernel error alone there is far below machine precision.
        assert (L*np.sqrt(.05)/2)**(-8) < 1.e-24
        m = np.sqrt(t)
        deriv = pulse(t,d)*(1/np.tan(m/2)+(1+d)/np.tan((1+d)*m)-3/m)/(2*m)
        lam = deriv / (-p @ (Y/(Y+t)**2))
        C = pulse(t,d)-lam*steady(t)
        assert abs(mass*C - (1-e-lam*(B+e))) < 1.e-10
        print(f"{d:6.2f} {e:6.2f} {m:10.7f} {mass:10.7f} {lam:10.7f} {C:10.7f}")
