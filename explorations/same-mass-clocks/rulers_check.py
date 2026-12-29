"""D259 track C. Checks that do not reuse rulers_calc.py. Run: python rulers_check.py"""
import numpy as np
import mpmath as mp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.integrate import quad
rng = np.random.default_rng(259)
h = 1e-4
def slopes(f, p):
    out = []
    for i in range(len(p)):
        a, b = np.array(p, float), np.array(p, float); a[i] *= np.exp(h); b[i] *= np.exp(-h)
        out.append((np.log(f(a))-np.log(f(b)))/(2*h))
    return np.array(out)

# 1. optical 1s-2s and hyperfine with Dirac wavefunction factors (p = me, M, alpha), Z = 1 and 55
def dirac(n, k, Za): return 1/np.sqrt(1+(Za/(n-k+np.sqrt(k*k-Za*Za)))**2)
for Z in (1, 55):
    print("1. Dirac 1s-2s, Z=%d, slopes (me, alpha):" % Z, slopes(lambda p: p[0]*(dirac(2,1,Z*p[1])-dirac(1,1,Z*p[1])), [1., 1/137.036]).round(5))
br = lambda x: 1/(np.sqrt(1-x*x)*(2*np.sqrt(1-x*x)-1))       # Breit 1s relativistic factor
print("   hyperfine 1s point nucleus, Z=1, slopes (me, M, alpha):", slopes(lambda p: p[0]**2/p[1]*p[2]**4*br(p[2]), [1, 1836., 1/137.036]).round(5))

# 2. anharmonic molecule, V = me a^2 v(r me a). Diagonalise; no harmonic formula used.
def levels(p, vec=False):
    me, M, a = p; Eh, a0 = me*a*a, 1/(me*a)
    x = np.linspace(.8, 4.2, 6000); dx = x[1]-x[0]
    v = .17*(1-np.exp(-1.0*(x-1.4)))**2 + .01*(x-1.4)**4     # quartic stands for external confinement scaled with the body
    T = 1/(2*M*a0*a0)/Eh
    w, u = eigh_tridiagonal(2*T/dx**2+v, -T/dx**2*np.ones(len(x)-1), select="i", select_range=(0, 1))
    return w*Eh
p0 = [1., 918., 1/137.036]
k = slopes(lambda p: levels(p)[1]-levels(p)[0], p0); g = slopes(lambda p: levels(p)[0], p0)
print("2. vibrational line slopes (me, M, alpha):", k.round(4), "mass sum %.7f" % (k[0]+k[1]))
print("   ground-state (zero-point) energy slopes:", g.round(4), "mass sum %.7f" % (g[0]+g[1]))
# Hellmann-Feynman: static charge of the ground state is <dH/dphi> at fixed quantum number
x = np.linspace(-9, 9, 3000); dx = x[1]-x[0]
H = lambda s: (2*np.exp(-s)/(2*dx*dx)+np.exp(2*s)*x*x/2+.05*np.exp(5*s)*x**4, -np.exp(-s)/(2*dx*dx)*np.ones(len(x)-1))
w, u = eigh_tridiagonal(*H(0), select="i", select_range=(0, 0)); u = u[:, 0]
d1, o1 = [(a-b)/(2*h) for a, b in zip(H(h), H(-h))]
hf = (d1*u*u).sum()+2*(o1*u[1:]*u[:-1]).sum()
fd = (eigh_tridiagonal(*H(h), select="i", select_range=(0, 0))[0][0]-eigh_tridiagonal(*H(-h), select="i", select_range=(0, 0))[0][0])/(2*h)
print("   <dH/dphi> = %.8f, dE0/dphi = %.8f" % (hf, fd))

# 3. several scalars: masses exp(alpha.phi), direct accelerations and clock rates, compare with sum rule
mp.mp.dps = 50
nF = 3; G = rng.normal(size=(nF, nF)); G = G@G.T; Gi = np.linalg.inv(G)
aS, aA, kT = (rng.normal(size=nF)*.02 for _ in range(3)); mu, r0 = 1e-13, 1.
eps = 3e-3                                          # transition energy / ground rest energy
dot = lambda v, r: -mp.mpf(float(v@Gi@aS))*mu/r      # v.phi(r), phi = -G^-1 aS mu/r
mg = lambda r: mp.exp(dot(aA, r)); nu = lambda r: eps*mp.exp(dot(kT, r)); mx = lambda r: mg(r)+nu(r)
lap = lambda r: mp.sqrt(1-2*mp.mpf(mu)/r)
def acc(m, r=1): return -mp.diff(lambda q: mp.log(m(q)*lap(q)), r)       # rest acceleration, lowest order in mu
R = 2; rate = lambda r: nu(r)/eps*lap(r)
beta_vs_g = mp.log(rate(R)/rate(1))/(-acc(mg)*(1-mp.mpf(1)/R))-1
eta = 2*(acc(mx)-acc(mg))/(acc(mx)+acc(mg)); s = float(aA@Gi@aS); f5 = lambda z: mp.nstr(z, 7)
print("3. eta(excited, ground) =", f5(eta), "; [eps/(1+eps)] beta =", f5(eps/(1+eps)*beta_vs_g))
print("   beta against ground-state free fall", f5(beta_vs_g), "; (k-aA).aS/(1+aA.aS) = %.6e" % ((kT-aA)@Gi@aS/(1+s)))

# 4. light in the same field against the orbit of body A
b = 3e3*mu
defl = 4*mu/b*quad(lambda t: np.cos(t)/2, -np.pi/2, np.pi/2)[0]   # first-order transverse integral, scalar decouples
GMorb = float(-acc(mg))
print("4. gamma-1 from deflection and orbit %.6e ; -2 s/(1+s) = %.6e  (light sees only the tensor part: input)" % (defl*b/(2*GMorb)-2, -2*s/(1+s)))

# 5. change of conformal frame g -> exp(2 w.phi) g: charges shift, observables do not
w5 = rng.normal(size=nF)*.05
for fr in (0, 1):
    L = lambda r: lap(r)*mp.exp(fr*dot(w5, r)); f = lambda q, r: mp.exp(dot(q-w5*fr, r))*L(r)   # local mass or frequency times lapse
    aa, ab = (mp.diff(lambda r: mp.log(f(q, r)), 1) for q in (aA, kT))
    print("5. frame %d: clock ratio-1" % fr, mp.nstr(f(kT, R)/f(kT, 1)-1, 10), "; differential fall", f5(2*(aa-ab)/(aa+ab)), "; bare k.aS %.4e" % ((kT-w5*fr)@Gi@aS))

# 6. number of scalars = rank of source-clock matrix; one scalar makes every 2x2 minor vanish
for n in (1, 2, 3):
    d = rng.normal(size=(5, n)); Q, S = rng.normal(size=(6, 5)), rng.normal(size=(5, 5))
    m = (Q-Q[0])@d@d.T@S.T
    print("6. fields %d: rank %d, largest 2x2 minor of block %.1e" % (n, np.linalg.matrix_rank(m), abs(np.linalg.det(m[1:3, :2]))))
