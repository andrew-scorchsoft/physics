"""Referee 6: can drag hide the copper heat, and how cold must its bath be? Runs in seconds.
Rule used (referee6_floor.py, part 1): (rate up)(rate down) >= floor^2 at each frequency and wavelength. Drag in the field's
own delayed response (b = Im chi/Re chi) can lower the rate up to sqrt(1+b^2)-b. Drag from any other bath can't lower it at all."""
import numpy as np
from scipy.integrate import quad
hb, G, kB, u = 1.054571817e-34, 6.6743e-11, 1.380649e-23, 1.66053907e-27
M, th, a, T, ok = 63.546*u, 343., 6e-15, .01, 1e-10
P = 3*hb*G/(2*a**3); Pm = P*M/3
print(f"classical balance P = 3kT x drag: floor {Pm/kB/T:.4f}/s; 580 W/kg {580*M/3/kB/T:.0f}/s (bath at absolute zero; at the copper's own temperature it drains nothing)")
U = lambda T: 9*kB*T*(T/th)**3*quad(lambda x: x**3/np.expm1(x), 1e-9, min(th/T, 200))[0]/M
print(f"energy in the vibrations at 0.01 K is {U(T)/(3*kB*T/M):.1e} of 3kT, so drag after the heat arrives needs {P/U(T):.0e}/s: hopeless")
up = lambda b: 1/(np.sqrt(1+b*b)+b)
F = lambda y: 3*(np.sin(y)-y*np.cos(y))/y**3 if y > 1e-2 else 1-y*y/10
den = quad(lambda y: y*y*F(y)**2, 0, 60, limit=500)[0]
def left(g, wmax=np.inf):                 # heat left if drag g is the same at every frequency below wmax; kicks cost hbar k^2/2M
    f = lambda y: y*y*F(y)**2*(up(hb*w*g/2/Pm) if (w := hb*(y/a)**2/2/M) < wmax else 1)
    return P*quad(f, 0, 60, limit=800)[0]/den
from scipy.optimize import brentq
g0 = np.exp(brentq(lambda l: np.log(left(np.exp(l))/ok), -14, 3))
print(f"drag in the field's own response, same at all frequencies: {left(.0125):.1e} W/kg left at 0.0125/s; least drag that leaves 1e-10 is {g0:.1e}/s")
for w in (1e14, 1e18, 1e19, 1e20, 1e21): print(f"   but if it stops above {w:.0e} rad/s, 0.0125/s leaves {left(.0125, w):.1e} W/kg")
print(f"   it needs the field's response to be mostly drag above {2*Pm/hb/.0125:.0e} rad/s at 0.0125/s, or {2*Pm/hb/g0:.0e} at the least drag (a lag of {hb*g0/2/Pm:.0e} s)")
wd = kB*th/hb; g1 = Pm*1.5/wd/hb/(ok/P)
print(f"   (if the noise were smooth over atoms, so the kicks were phonons, it would need {g1:.0f}/s)")
for g in (.0125, g0):
    Tb = np.exp(brentq(lambda l: np.log(g*U(np.exp(l))/ok), -8, 3)); print(f"bath at drag {g:.1e}/s must be below about {Tb:.2f} K, or it heats the copper by more than 1e-10 W/kg itself")
R0, lim = 6.8e-16, 7e-36; print(f"carbon: rate up to 7e-36 needs a summed rate down of {R0**2/lim:.0e}/s, or {R0**2/lim/5:.0e} for each excited state")
print("moving bodies, if the drag has a fixed rest frame (field lag as above):")
for v in (3e4, 3.7e5):
    m = 55.85*u; wc = 2*Pm/hb/g0
    num = quad(lambda y: quad(lambda mu: max(0, (y/a)*v*mu-hb*(y/a)**2/2/m)**2, 0, 1, limit=200)[0]*F(y)**2, 0, 40, limit=400)[0]/a
    print(f"   iron at {v:.0e} m/s slows at {2*G*m**2/np.pi/wc*num/(m*v*v/2):.0e}/s, i.e. in {1/(2*G*m**2/np.pi/wc*num/(m*v*v/2))/3.156e7:.1g} years")

print("same sums with copper's soft edge (Fermi shape 4.162, 0.570 fm) instead of a sharp ball:")
r = np.linspace(.01, 25, 2500)*1e-15; m = r*r/(1+np.exp((r-4.162e-15)/.57e-15)); m /= m.sum()
k = np.linspace(1e12, 1.2e16, 6000); f2 = np.array([(m*np.sinc(q*r/np.pi)).sum() for q in k])**2; w = hb*k*k/2/M
PF = hb*G/np.pi*(k*k*f2).sum()*(k[1]-k[0]); pm = PF*M/3
lf = lambda g, wm=np.inf: PF*(k*k*f2*np.where(w < wm, up(hb*w*g/2/pm), 1)).sum()/(k*k*f2).sum()
g2 = np.exp(brentq(lambda l: np.log(lf(np.exp(l))/ok), -14, 3)); print(f"   floor {PF:.3f} W/kg, least drag {g2:.1e}/s, bath below {np.exp(brentq(lambda l: np.log(g2*U(np.exp(l))/ok), -8, 3)):.2f} K")
print("   at 0.0125/s, heat left if the drag stops above w:", {f"{x:.0e}": f"{lf(.0125, x):.0e}" for x in (1e14, 1e19, 1e20, 2e20, 3e20, 5e20, 1e21)})
