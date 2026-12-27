"""Energy in electron pairs from slow kicks, trace-only Newton pull, 1/Q from 52 micrometres to 1 metre. Own derivation.
Rate per d4P/(2pi)^4 = 1/2 * int d4p1/(2pi)^4 F(p1)F(p2) sum|X|^2 dPhi2, F = 4 pi G/Q^2, and d4p1 = (pi/2) dQ1^2 dQ2^2 as Q -> 0."""
import numpy as np
from kicks import *
me = 0.51099895e6; G = 1/1.220890e28**2; hbar = 6.582120e-16; hc = 1.9732698e-5; yr = 3.15576e7
age = 13.8e9*yr/hbar
J = JProj(True, nth=60)
D = Dirac(1.)
GL = np.polynomial.legendre.leggauss(400)
def direct(M):   # check: X = ubar(l1+1)v/(l1^2-1)+..., traces off-shell parts removed; spin sum by explicit spinors
    b = np.sqrt(1-4/M**2); y, w = GL; Y = np.arctanh(b)
    c = np.tanh(Y*y)/b; w = w*Y/np.cosh(Y*y)**2/b      # resolves the forward peak of very heavy pairs
    n = np.stack([np.sqrt(np.maximum(1-c*c,0)), 0*c, c], -1); E = M/2; q = np.concatenate([np.full((400,1),E), E*b*n], -1)+0j; qp = q*np.array([1,-1,-1,-1])
    X = 0
    for sgn in (1,-1):
        l = q-np.array([M/2,0,0,sgn*M/2]); X = X+D.out1(q)@D.prop(l)@D.in2(qp)
    return b/(32*np.pi**2)*2*np.pi*(w@(abs(X)**2).sum((1,2)))
def direct3(M):
    n = J.n; b = np.sqrt(1-4/M**2); E = M/2; q = np.concatenate([np.full((len(n),1),E), E*b*n], -1)+0j; qp = q*np.array([1,-1,-1,-1])
    X = 0
    for sgn in (1,-1):
        l = q-np.array([M/2,0,0,sgn*M/2]); X = X+D.out1(q)@D.prop(l)@D.in2(qp)
    X = X-J.low(X); return b/(32*np.pi**2)*(J.w@(abs(X)**2).sum((1,2)))
lm = np.linspace(np.log(2.0001), np.log(4e4), 160); tab = np.array([direct(np.exp(x)) for x in lm])
print("spin-summed |X|^2 over phase space, all J, and J>=3 share (pair mass in electron masses)")
for M in (2.5, 4, 8, 20): print(f"  M={M}: {direct(M):.5f}  J>=3 {direct3(M)/direct(M):.3f}")
Kg = np.geomspace(2*me*1.0001, 3e10, 3000)
def shape(number):        # running integral over K, constants left out
    out = np.zeros(len(Kg))
    for i, k0 in enumerate(Kg):
        u = np.linspace(np.log(4.0001*me**2), np.log(k0**2), 300); s = np.exp(u)
        f = 0.5*s*4*np.pi*np.sqrt(np.maximum(k0**2-s, 0))*np.interp(0.5*np.log(s/me**2), lm, tab)
        out[i] = np.trapezoid(f, u)*(1 if number else k0)
    return np.r_[0, np.cumsum(np.diff(Kg)*(out[1:]+out[:-1])/2)]
sh = {b: shape(b) for b in (False, True)}
def const(qmax, qmin, share):
    L = 2*np.log(qmax/qmin)
    return share*age*0.5*(np.pi/2)*(4*np.pi*G)**2*L**2/(2*np.pi)**8*me**4/hc**3
def rho(K, qmax=1/52e-6, qmin=1., share=1., number=False): return const(qmax, qmin, share)*np.interp(K, Kg, sh[number])
def solve(target, qmax=1/52e-6, qmin=1., share=1., number=False): return np.interp(target, const(qmax, qmin, share)*sh[number], Kg)
print("energy at 1 GeV, eV/cm^3: all J", rho(1e9), " x0.55:", rho(1e9)*.55)
print("critical density 4.8 keV/cm^3 passed at GeV: all J", solve(4800)/1e9, " x0.55:", solve(4800, share=.55)/1e9, " x0.1:", solve(4800, share=.1)/1e9)
print("kicks between 52 and 104 micrometres only:", solve(4800, qmin=1/104e-6)/1e9)
print("2e-7 electrons per cm^3 (one electron a pair) passed at GeV:", solve(2e-7, number=True)/1e9)
eps = 6.34e-4; g = np.sqrt(3000/(4/3*eps)); print("electron energy whose mean scattered microwave photon is 3 keV, GeV:", g*me/1e9, "; cooling time Gyr:", 3*0.511e6/(4*2.998e10*6.652e-25*0.2606*g)/yr/1e9)
print("boost of a 52 micrometre kick in a 1 GeV pair:", 0.5e9/(hc/52e-4))
