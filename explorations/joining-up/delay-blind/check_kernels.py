"""Second way for T_min: separate code (Monte Carlo style of one-kernel tests, own integrals, sky() from glow/scripts/sky.py).
Glow at E0 today = int dz (c/H)(1+z)^-3 C int_{E0(1+z)}^inf S(E) dE, C = l^2 mu^4/(8 pi^3)."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../glow/scripts'))
import numpy as np, sky
from scipy.optimize import brentq
HB = 6.582119569e-16
def glow_over_sky(S, L):
    C = sky.l2/L**4/(8*np.pi**3); e = np.logspace(3, 14, 22001); s = S(e)
    G = np.concatenate([np.cumsum((s[1:]+s[:-1])[::-1]/2*np.diff(e)[::-1])[::-1], [0]])/sky.hc
    z = np.linspace(0, 1, 101); E0 = np.logspace(np.log10(3e3), np.log10(8.2e11), 150); r = []
    for x in E0:
        n = np.trapezoid(np.interp(x*(1+z), e, G)*C*(1+z)**-3/sky.H(z), z)*sky.c
        r.append(n/sky.hc*sky.c/(4*np.pi)*1e-4/sky.obs(x))
    return max(r)
def ga(n, T): 
    def S(e): x = e*T/HB/n; h = np.exp(-n*np.log1p(-1j*x)); return np.maximum(abs(h)+h.imag, 1e-15*abs(h))
    return S
for L, T0 in ((40e-6, 3.94e-21), (10e-6, 1.87e-20), (1., 2.62e-26)):
    print(f"L={L:g} m")
    for n in (3, 6, 12, 30):
        T = np.exp(brentq(lambda l: np.log(glow_over_sky(ga(n, np.exp(l)), L)), np.log(T0/30), np.log(T0*300)))
        print(f"   single bump t^{n-1} exp(-t/tau): T = {T:.2e} s = {T/T0:.2f} x the lower bound")
    print(f"   exponential kernel at 100 x bound: glow/sky = {glow_over_sky(ga(1, 100*T0), L):.1e};  sharp delay at 100 x bound: {glow_over_sky(lambda e: 1+np.sin(e*100*T0/HB), L):.1e}")
    print(f"   at a tenth of the bound, best of these bumps gives glow/sky = {min(glow_over_sky(ga(n, T0/10), L) for n in (3,6,12,30)):.1e}")
