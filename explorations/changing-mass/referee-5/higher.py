"""Theorem H: the constants in H2, H3, H4 and the divergence used for D = 3."""
import numpy as np
from scipy import integrate, optimize
rng = np.random.default_rng(5); t = 1.
# D=4: total mass of G0(y,.)G0(.,x) with a narrow Gaussian in place of each delta
for e in (.02, .005):
    d = lambda x: np.exp(-x*x/2/e/e)/e/np.sqrt(2*np.pi)
    T, r = np.meshgrid(np.linspace(.5-9*e, .5+9*e, 1201), np.linspace(.5-9*e, .5+9*e, 1201), indexing='ij'); h = 18*e/1200
    print(f"D=4 light-cone product, delta width {e}: {np.sum(4*np.pi*r*r*d(T-r)*d(t-T-r)/(4*np.pi*r)**2)*h*h:.6f}   1/8pi = {1/8/np.pi:.6f}")
w = .02; a = rng.uniform(-w, w, (4000000, 2)); a = a[(a**2).sum(1) < w*w]; T = .5+a[:, 0]; r = .5+a[:, 1]
print(f"tube volume / (pi^2 tau^2 w^2): {np.mean(4*np.pi*r*r)*np.pi*w*w/(np.pi**2*w*w):.4f}   share of the tube inside the interval: {np.sum(r*r*((r < T)&(r < 1-T)))/np.sum(r*r):.4f}")
rho = 1e8
for frac in (1, .25):
    f = lambda w: -w/16/np.pi*np.exp(-rho*frac*np.pi**2*w*w); m = optimize.minimize_scalar(f, bounds=(0, 1e-3), method='bounded', options={'xatol': 1e-12})
    lead = max(x/16/np.pi*(1-rho*frac*np.pi**2*x*x) for x in np.linspace(0, 2/np.pi/np.sqrt(rho), 20001))
    print(f"H4 floor times sqrt(rho)*tau/g, tube share {frac}: {lead*1e4:.6f}   formula {1/24/np.sqrt(3)/np.pi**2/np.sqrt(frac):.6f}   with the exact Poisson probability {-m.fun*1e4:.6f}")
# D=3: int_R (2 pi)^-4 /(s1 s2) d^3z in coordinates s1 = t^2-r^2, s2 = (1-t)^2-r^2: d^3z = 2 pi r dt dr = (pi/2) ds1 ds2 (since |J| = 4 r tau)
for d in (1e-2, 1e-4, 1e-6, 1e-8):
    # t = (1+s1-s2)/2, r^2 = t^2-s1 >= 0  <=> sqrt(s1)+sqrt(s2) <= 1
    I = integrate.quad(lambda x: np.log(max((1-np.exp(x/2))**2/d, 1.)), np.log(d), 2*np.log(1-np.sqrt(d)), limit=400)[0]*np.pi/2/(2*np.pi)**4
    print(f"D=3 floor integral, delta={d:.0e}: {I:.5f}   divided by log(1/delta)^2: {I/np.log(1/d)**2:.6f}   limit {np.pi/2/(2*np.pi)**4:.6f}")
