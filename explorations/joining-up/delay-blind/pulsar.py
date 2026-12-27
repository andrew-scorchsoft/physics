"""What a plain delay does to moving bodies, and the largest delay the pulsars allow.

Law: G_ab[h] = 8 pi G int h(t') T_ab(t-t') dt'. Slow bodies feel Newton's pull of where everything WAS, t' ago.
(1) self-drag. A body moving at w feels its own mass centred w T behind it:
      a = -Gam w,  Gam = g T,  g = (4 pi G/3) int rho^2 dV / M >= G M/R^3  (uniform is the least, Cauchy-Schwarz).
(2) mutual lag. Orbits speed up:  Pdot = +24 pi^2 (m1 m2/M^2) T/P for circular orbits.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import spherical_jn
G, c, Ms, hb, eV = 6.67430e-11, 299792458., 1.98841e30, 1.054571817e-34, 1.602176634e-19
print("A. self-drag formula, three ways (n=1 polytrope, G=M=R=1; lag d)")
rc = np.pi/4; rho = lambda r: rc*np.sinc(r)                       # mass 1
M = quad(lambda r: 4*np.pi*r*r*rho(r), 0, 1)[0]
g1 = 4*np.pi/3*quad(lambda r: 4*np.pi*r*r*rho(r)**2, 0, 1)[0]/M
def rk(k): return 4*np.pi*quad(lambda r: r*np.sin(k*r)/k*rho(r), 0, 1, limit=200)[0]
ks = np.linspace(1e-3, 60, 1500); rr = np.array([rk(k) for k in ks])
for d in (.01, .1, .5, 1.):
    f = 2/np.pi*np.trapezoid(rr**2*ks*spherical_jn(1, ks*d), ks)   # -dU/dd of the overlap energy
    print(f"   lag {d}: force/(M d) = {f/d:.4f}   local formula {g1:.4f}   ( GM/R^3 = 1, ratio pi^2/6 = {np.pi**2/6:.4f})")
rng = np.random.default_rng(1); N = 400000
rs = np.linspace(0, 1, 4001); m = np.sin(np.pi*rs)-np.pi*rs*np.cos(np.pi*rs); m /= m[-1]
def samp(n):
    r = np.interp(rng.random(n), m, rs); u = rng.normal(size=(n, 3)); return r[:, None]*u/np.linalg.norm(u, axis=1)[:, None]
x = samp(N); d = .1; y = x-np.array([-d, 0, 0]); r = np.linalg.norm(y, axis=1)   # own mass centred at -d
a = -np.interp(r, rs, m, right=1.)[:, None]*y/r[:, None]**3
print(f"   Monte Carlo over mass elements, lag .1: {-a[:,0].mean()/d:.4f} +- {a[:,0].std()/d/N**.5:.4f}")
print("B. two bodies integrated with lagged pulls (expansion to first order in T replaced by explicit lag v T)")
def orbit(m1, m2, T, g1T, g2T, V, n=20, e=0.):
    Mt = m1+m2; v = np.sqrt((1+e)/(1-e)*Mt); X0 = np.array([m2/Mt*(1-e), 0, -m1/Mt*(1-e), 0, *(np.array([0, m2/Mt*v])+V), *(np.array([0, -m1/Mt*v])+V)])
    if e == 0: X0[4:] = [V[0], V[1]+m2/Mt*v, V[0], V[1]-m1/Mt*v]
    def rhs(t, X):
        x1, x2, v1, v2 = X[:2], X[2:4], X[4:6], X[6:8]
        A = x1-(x2-v2*T); B = x2-(x1-v1*T)
        return np.r_[v1, v2, -m2*A/np.linalg.norm(A)**3-g1T*v1, -m1*B/np.linalg.norm(B)**3-g2T*v2]
    s = solve_ivp(rhs, (0, 2*np.pi*n), X0, rtol=1e-12, atol=1e-13, dense_output=False, method='DOP853', max_step=.1)
    X = s.y; dr = X[:2]-X[2:4]; dv = X[4:6]-X[6:8]; E = .5*(dv**2).sum(0)-Mt/np.sqrt((dr**2).sum(0)); P = 2*np.pi*Mt/(-2*E)**1.5
    k = (s.t > 0); return np.polyfit(s.t, P, 1)[0]
for (m1, m2, T, a1, a2, V, e) in [(.5, .5, 1e-5, 0, 0, (0, 0), 0), (.7, .3, 1e-5, 0, 0, (0, 0), 0), (.5, .5, 0, 1e-6, 1e-6, (0, 0), 0), (.7, .3, 0, 1e-6, 3e-7, (0, 0), 0), (.7, .3, 0, 1e-6, 3e-7, (0, 0), .3)]:
    pred = 24*np.pi**2*m1*m2*T/(2*np.pi)-3*(a1*m2+a2*m1)*2*np.pi
    print(f"   m={m1},{m2} T={T} drag=({a1},{a2}) e={e}: Pdot = {orbit(m1, m2, T, a1, a2, np.array(V, float), e=e):.4e}, formula {pred:.4e}")
print("C. what a delay does to neutron stars:  g = Gam/T")
for R in (10, 11.36, 12, 13, 14, 15):
    print(f"   1.29 Msun, R={R} km: GM/R^3 = {G*1.29*Ms/(R*1e3)**3:.2e} /s^2;  n=1 profile x1.645 = {1.645*G*1.29*Ms/(R*1e3)**3:.2e}")
gl = lambda m, R=14.: G*m*Ms/(R*1e3)**3                            # least favourable to us: uniform, 14 km
print("D. limits on T.   Drag:  Pdot = -3 P (Gam1 m2 + Gam2 m1)/M  (any eccentricity)")
D = 86400.
def lim(name, m1, m2, P, dP, two_ns, note):
    Mt = m1+m2; ge = (gl(m1)*m2+(gl(m2)*m1 if two_ns else 0))/Mt; T = dP/(3*P*ge)
    print(f"   {name:16s} drag allowed |dPdot| < {dP:.1e}  -> Gam_eff < {dP/3/P:.1e} /s,  T < {T:.1e} s   {note}"); return T
Tdp = lim("J0737-3039A/B", 1.338185, 1.248868, .1022515592973*D, 1.3e-4*1.247827e-12, True, "95%, eqs (47),(48) of 2112.06795")
lim("B1913+16", 1.438, 1.390, .322997448918*D, (1-.9983+2*.0016)*2.40263e-12, True, "2 sigma, 1606.02744: 0.9983(16)")
lim("J1713+0747", 1.33, .290, 67.8251*D, (2*.15-.03)*1e-12, False, "2 sigma, 1802.09206: residual 0.03(15)e-12, pulsar only")
lim("J0437-4715", 1.418, .221, 5.7410459*D, (.66+2*1.3)/156.3*3.76e-12, False, "2 sigma, 2407.07132 Shklovskii vs VLBI distance, pulsar only")
P = .1022515592973*D
print(f"   mutual lag alone in J0737: Pdot=+{24*np.pi**2*.2497/P:.2e} T -> T < {1.6e-16/(24*np.pi**2*.2497/P):.1e} s; ratio drag/lag = {3*P*gl(1.29)/(24*np.pi**2*.2497/P):.1e}")
print("E. ordinary bodies")
def poly3():
    f = lambda x, y: [y[1], -max(y[0], 0)**3-2/x*y[1]]; ev = lambda x, y: y[0]; ev.terminal = True
    s = solve_ivp(f, (1e-6, 10), [1, 0], events=ev, rtol=1e-10, dense_output=True); X = s.t[-1]; x = np.linspace(1e-6, X, 20000); th = np.clip(s.sol(x)[0], 0, None)
    return X**3/3*np.trapezoid(x*x*th**6, x)/np.trapezoid(x*x*th**3, x)**2
s = poly3()
gs = G*Ms/6.957e8**3*s; ge = 1.2*G*5.972e24/6.371e6**3
gw = G*.6*Ms/(8.8e6)**3*2
yr = 3.156e7
print(f"   Sun g = {gs:.1e} /s^2 (n=3 model, {s:.1f} x GM/R^3), Earth g ~ {ge:.1e}, 0.6 Msun white dwarf g ~ {gw:.1e}")
print(f"   Earth's year: a drift like Gdot/G ~ 1e-13/yr gives Gam < {1e-13/yr:.0e} /s -> T < {1e-13/yr/ge:.0e} s")
print(f"   Sun pulled back at 370 km/s relative to planets: a = {gs*3.7e5:.1f} T m/s^2")
print("F. at the least delays the glow allows")
for L, T in (("40 um", 3.9e-21), ("10 um", 1.87e-20), ("1 m", 2.6e-26)):
    print(f"   {L}: T={T:.2e} s: neutron star Gam={gl(1.29)*T:.1e}/s, e-folding {1/gl(1.29)/T/yr:.1e} yr; J0737 Pdot = {-3*P*gl(1.29)*T:.1e} vs measured -1.2478e-12; ratio T_min/T_max = {T/Tdp:.1e}")
