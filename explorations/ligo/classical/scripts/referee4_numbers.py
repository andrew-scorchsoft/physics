"""Referee 4: the note's headline numbers, from its printed inputs and the sources' formulas."""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici, j1
G, c, h, u, me = 6.6743e-11, 299792458., 6.62607015e-34, 1.66053907e-27, 9.1093837e-31
hb = h/2/np.pi
def clust(kDa, v, rho=980., L=.983, d=133e-9):
    M = kDa*1e3*u; V = M/rho; R = (3*V/4/np.pi)**(1/3); s = h*L/(M*v*d); T = 2*L/v
    return M, V, R, s, T
def allowed(M, R, v, tau=2.84e15, lc=1e-8, L=.983, d=133e-9):     # Pedalino, R_l formula, l=1
    sq = hb/lc; LT = M*v*d*d/h
    sj = lambda x: (np.sin(x)-x*np.cos(x))/x**2 if x > 1e-4 else x/3
    f = lambda x: 1-sici(x)[0]/x if x > 1e-4 else x*x/18
    I = quad(lambda z: np.exp(-z*z/2)*sj(R*sq/hb*z)**2*f(d*sq*L/hb/LT*z), 0, 12, limit=400)[0]
    return 2*np.sqrt(2/np.pi)*(3*hb*M/(R*sq*me))**2*L/(v*tau)*I
def ligo(Om, H0=67.9e3/3.0857e22, f=25.): return 12*np.pi**2*Om*(H0/2/np.pi/f)**3
Y, Yl = ligo(7.5e-10), ligo(2.6e-10)
M, V, R, s, T = clust(172, 160); E = allowed(M, R, 160)
print(f'R={R*1e9:.2f}nm s={s*1e9:.0f}nm T={T*1e3:.2f}ms clear={1-2*R/s:.3f} N={172/22.99*1e3:.0f} E={E:.3f}  1/alpha<{Y:.2e},{Yl:.2e}')
K = 8*np.pi**2*G**2/c**3
need = lambda M, V, t, E, tie=2/3: tie*2*K*M*M/V*t/E          # least 1/alpha
def show(n, x): print(f'{n:52s} uniform {x/Y:9.3g}   log-uniform {x/Yl:9.3g}')
t = T*(1-2*R/s)
show('mean cluster, Theorem 1', need(M, V, t, E))
show('  full positivity', need(M, V, t, E, .75))
N = 172e3/22.99; A = 23; mn = M/N
for r in (3e-15*np.sqrt(5/3),): show('nuclei, rms 3 fm', need(M, 1, t, E)*N*(mn/M)**2/(4/3*np.pi*r**3))
for d, lab in ((133e-9, '133 nm'), (107e-9, '107 nm')):
    show('2022 size x size x '+lab, need(M, (2*R)**2*d, T, E))
    show('2025 printed, D2 = 1/alpha '+lab, 2*G**2*N**(2/3)*M*M*T/E/c**3/d**3)
    show('2025 printed, D2 = scalar, full positivity '+lab, 2*G**2*N**(2/3)*M*M*T/E/c**3/d**3/4)
    show('2025 volume, action factors '+lab, need(M, d**3, T, E))
    show('2024 printed 1e-15 '+lab, 2*G**2*N**(2/3)*M*M*T/E/c**3/(1e-15*d*d))
for x in (.25, .1, .01, .001): print('scalar/tensor ratio at (alpha-3beta)/alpha =', x, ' ->', round((1+8*x)/(3*x), 1))
for m in (143, 197):
    a = clust(m, 160); show(f'all at {m} kDa', need(a[0], a[1], a[4]*(1-2*a[2]/a[3]), allowed(a[0], a[2], 160)))
m = clust(1000, 25); x = need(m[0], (133e-9)**3, m[4], E)
print('1 MDa at 25 m/s, 2025 volume: short by', x/Y, ' fringe exponent at LIGO limit', E*x/Y, 'gap nm', m[3]*1e9)
print('weakest (printed, scalar) for 1 MDa:', 2*G**2*(1e6/22.99)**(2/3)*m[0]**2*m[4]/E/c**3/(133e-9)**3/4/Y)
print('dv for 1e-15 m:', hb/2/M/1e-15)
print('one-loop change in 1/alpha, relative:', (133/10)/(16*np.pi**2)*np.log(1e22)*Y)
# free flight: Weyl operator exp(i(kx+..)) through 2 gratings; gap history for orders l=1
L = .983; v = 160
g = lambda t: s*(1-abs(t-L/v)/(L/v)); tt = np.linspace(0, T, 200001); print('fraction of time gap>2R:', np.mean(g(tt) > 2*R))
# blurring: ball smeared by Gaussian sigma, integral m^2, need/allowed = 1
def smear(sig):  # int m^2 = int d3k/(2pi)^3 |mk|^2 e^{-k^2 sig^2} ; pair cross term with gap
    ff = lambda k: (3*(np.sin(k*R)-k*R*np.cos(k*R))/(k*R)**3)**2
    k = np.linspace(1e3, 8/max(sig, 2e-9), 40000); gg = g(np.linspace(0, T, 401))
    w = k*k/(2*np.pi**2)*ff(k)*np.exp(-(k*sig)**2)
    val = [np.trapezoid(w*(1-np.sinc(k*q/np.pi)), k) for q in gg]
    return 2*M*M*np.mean(val)*T
for sig in (0, 5e-9, 10e-9, 15e-9, 20e-9): print('blur nm', sig*1e9, 'short by', 2/3*K*smear(sig)/E/Y)
