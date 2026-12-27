"""Referee's own checks of the sound-cone law.  Shares nothing with ../scripts.
A. analytic in the forward tube: Cauchy's theorem along random lines, edge included, in frames moving at any speed.
B. the size bound |g| <= (1 + b^2 a^2 max(k,|w|)^2)^-4, b^2 = 1-c_s^2, at EVERY real momentum.
C. the sum rule T(v) = (2/pi) int (1-Re g(w,vw)) dw/w^2 = n a [sqrt(1/c_s^2-v^2)+sqrt(1-v^2)].
D. the referee's new formula: T(v) from T(0) and the drag d(x) on bodies slower than light.
"""
import numpy as np
from scipy.integrate import quad
rng = np.random.default_rng(7)
def Z(w, k2, c):
    z = np.sqrt(k2-(w/c)**2+0j); return np.where(z.real < 0, -z, z)
def g(w, k2, a, cs, n=8): return ((1+a*Z(w, k2, cs))*(1+a*Z(w, k2, 1.)))**-n
def cut(w, k2, a, cs, n=8):                     # real momenta, approached from the tube
    def z(c):
        q = k2-(w/c)**2; return np.where(q >= 0, np.sqrt(abs(q)), -1j*np.sign(w)*np.sqrt(abs(q)))
    return ((1+a*z(cs))*(1+a*z(1.)))**-n
if __name__ == "__main__":
    print("A. CAUCHY.  p = p0 + z*eta, p0 real, eta timelike or lightlike future vector, Im z > 0. int g(z)/(z-z0)... = g(z0), int g/(z-z0*) = 0")
    worst = [0, 0]
    x = np.tan(np.linspace(-np.pi/2, np.pi/2, 400002)[1:-1]); dx = (1+x*x)*(np.pi/400001)
    for t in range(80):
        cs = rng.choice([.02, .1, .5, .9]); v = rng.normal(size=3); v /= np.linalg.norm(v); v *= rng.choice([1., rng.uniform(0, 1), 1-10**rng.uniform(-4, -1)])
        w0 = rng.normal()*2; k0 = rng.normal(size=3); a = 10**rng.uniform(-1, .5)
        zz = x+1e-9j; f = g(w0+zz, ((k0[None]+zz[:, None]*v[None])**2).sum(1), a, cs); p = .3+.4j
        G0 = complex(g(np.array(w0+p), ((k0+p*v)**2).sum(), a, cs))
        I1 = (f/(x-p)*dx).sum()/(2j*np.pi); I2 = (f/(x-np.conj(p))*dx).sum()/(2j*np.pi)
        worst = [max(worst[0], abs(I1-G0)), max(worst[1], abs(I2))]
    print("   80 lines: worst |rebuilt - g| = %.1e, worst leak = %.1e" % tuple(worst))
    m = 2*10**6; w = 10**rng.uniform(-4, 4, m); k = w*10**rng.uniform(-3, 3, m); near = rng.random(m) < .3
    csv = 10**rng.uniform(-3, -1e-3, m); k = np.where(near, w/np.where(rng.random(m) < .5, 1., csv)*(1+rng.normal(size=m)*10**rng.uniform(-8, -1, m)), k); k = abs(k)
    r = np.empty(m)
    q1 = k*k-w*w; qs = k*k-(w/csv)**2; mod = lambda q: np.where(q >= 0, 1+np.sqrt(abs(q)), np.sqrt(1+abs(q)))
    G = (mod(q1)*mod(qs))**-8.; B = (1+(1-csv**2)*np.maximum(k, w)**2)**-4.
    print("B. SIZE.  2 million real momenta, a = 1, c_s from 0.001 to 0.998: largest |g|/bound = %.6f, largest |g| = %.6f" % ((G/B)[B > 1e-250].max(), G.max()))
    print("C. SUM RULE along rays, and D. the drag formula")
    for cs in (.1, .5, .95):
        for v in (0., .6, .99):
            T = 8*(np.sqrt(cs**-2-v*v)+np.sqrt(1-v*v)); w = np.geomspace(1e-9, 1e9, 2000001); y = (1-cut(w, (v*w)**2, 1., cs).real)/w
            I = 2/np.pi*np.trapezoid(y, np.log(w))
            d = lambda x: 8*np.sqrt(max(x*x/cs**2-1, 0))
            h = lambda th: np.sin(th)*d(np.sin(th))/(1-(v*np.sin(th))**2)                 # x = sin th
            D = np.sqrt(1-v*v)*(8*(1/cs+1)+2/np.pi*v*v*quad(h, np.arcsin(cs), np.pi/2, limit=400)[0])
            print(f"   c_s = {cs}, v = {v}: exact {T:.5f}, sum rule {I:.5f}, from T(0) and drag {D:.5f}")
    # a different law, to test the formula D on something not built from square roots of quadratics alone: L = 2/(1/(-iw)+1/Z(1))
    L = lambda w, k2: 2/(1/(-1j*w)+1/Z(w, k2, 1.))
    for v in (.3, .9):
        T = L(1j, -v*v).real; T0 = L(1j, 0.).real
        d = lambda x: -L(x+1e-13j, 1.).imag
        D = np.sqrt(1-v*v)*(T0+2/np.pi*v*v*quad(lambda th: np.sin(th)*d(np.sin(th))/(1-(v*np.sin(th))**2), 0, np.pi/2, limit=400)[0])
        print(f"   parallel sum of a delay and a relativistic branch, v = {v}: exact {T:.5f}, formula {D:.5f}")
