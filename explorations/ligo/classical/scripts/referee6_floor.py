"""Referee 6: Theorem 3 rebuilt from scratch, and the numbers around it. Written before opening verify.py. Runs in under a minute."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
hb, G, c, kB, u, NA = 1.054571817e-34, 6.6743e-11, 2.99792458e8, 1.380649e-23, 1.66053907e-27, 6.02214076e23

print("1. Trade-off. Kernel for two histories: |phi-chi(TL+TR)/2|^2/(2 Sphi) + the environment's loss.")
print("   Its TL TR* part is Sf(+-w)/hb^2 - |chi|^2/(4 Sphi), which must be >= 0 at each SIGN of the frequency.")
rng = np.random.default_rng(1); worst = []
for _ in range(20000):                              # units hbar = Re chi = 1; b = Im chi (drag in the field's own response)
    b, sphi = 10**rng.uniform(-3, 4), 10**rng.uniform(-5, 5)
    need = (1 + b*b)/(4*sphi); fu, fd = need*(1 + rng.exponential(1, 2))
    worst.append((sphi + fu - b)*(sphi + fd + b))
print(f"   least (rate up)x(rate down)/floor^2 over 20000 random allowed cases: {min(worst):.4f}  (algebra: never below 1)")
t = np.linspace(0, 1, 7)[:, None]; T = np.sin(3*t + np.arange(5))*.7   # trajectories as vectors, random Hermitian kernels
def least(cmin):
    m = 9
    for s in range(300):
        q, _ = np.linalg.qr(rng.normal(size=(5, 5)) + 1j*rng.normal(size=(5, 5)))
        C = q @ np.diag([cmin, .2, .3, .5, 1]) @ q.conj().T; X = .2*rng.normal(size=(30, 5))
        K = np.exp(X @ C @ X.T); m = min(m, np.linalg.eigvalsh((K + K.conj().T)/2)[0])
    return m
print(f"   smallest eigenvalue of exp(T C T): {least(0.):.1e} when C >= 0, {least(-.5):.1e} when C has one negative eigenvalue")

print("\n2. Heat of a two-nucleus chain in a thermal state, by sums over levels (hbar=1, m=1, 1.7)")
n, L = 44, 11.; x = (np.arange(n) - n/2 + .5)*L/n; d = x[1] - x[0]; i = np.arange(n)[:, None] - np.arange(n)
with np.errstate(divide="ignore"): D = np.where(i == 0, np.pi**2/3, 2.*(-1.)**i/np.where(i == 0, 1, i)**2)/d**2
M1, M2 = 1., 1.7; I = np.eye(n); X1, X2 = np.meshgrid(x, x, indexing="ij")
V = .5*(X1 + .5)**2 + .5*(X2 - .5)**2 + .8*(X1 - X2)**2 + .05*X1**4
H = np.kron(D/2/M1, I) + np.kron(I, D/2/M2) + np.diag(V.ravel())
E, U = eigh(H); p = np.exp(-(E - E[0])/1.5); p /= p.sum(); dE = E[None] - E[:, None]
for k in (.4, 1.1, 2.):
    r = (M1*np.exp(1j*k*X1) + M2*np.exp(1j*k*X2)).ravel(); R = U.T @ (r[:, None]*U); W = np.abs(R)**2
    W = (W + W.T)/2                                 # +k and -k together
    white = np.einsum("i,ij,ij->", p, W, dE); up = lambda S: np.einsum("i,ij,ij,ij->", p, W, dE, S(np.abs(dE)))
    print(f"   k={k}: heat {white:.6f}, f-sum with no cross terms k^2(M1+M2)/2 = {k*k*(M1+M2)/2:.6f};"
          f" noise 1+5exp(-(w-3)^2) gives {up(lambda w: 1+5*np.exp(-(w-3)**2)):.4f}, 1+w^2 gives {up(lambda w: 1+w*w):.4f} (never less)")

print("\n3. The number")
floor = lambda a: 3*hb*G/(2*a**3)
F = lambda y: 3*(np.sin(y) - y*np.cos(y))/y**3 if y > 1e-3 else 1.
a = 6e-15; ks = quad(lambda y: y*y*F(y)**2, 0, 400, limit=2000)[0]/a**3
print(f"   closed form {floor(a):.4f} W/kg; straight k integral {hb*G/np.pi*ks:.4f}; at 5.03 fm {floor(5.035e-15):.4f}; ratio to 1e-10: {floor(a)/1e-10:.2e}")
sig = lambda P: (hb*G/(4*np.sqrt(np.pi)*P))**(1/3)
print(f"   Gaussian width that lowers the floor to 1e-10 W/kg: {sig(1e-10)*1e12:.2f} pm; to 1e-11: {sig(1e-11)*1e12:.2f} pm (Vinante & Ulbricht print 4.6 pm)")
Mcu = 63.546*u
print(f"   typical kick: k=1/a, energy hbar^2k^2/2M = {(hb/a)**2/2/Mcu/1.602e-19:.0f} eV, frequency {hb/a**2/2/Mcu:.1e} rad/s; ck there {c/a:.1e}")

print("\n4. Carbon-12")
B, R, N = .00397e-56, 4e-15, 9*100e6/120.19*NA
rate = G/hb*(4*np.pi/5)*(12*u/6)**2*B/R**5; allowed = 1329/(N*488*86400)
print(f"   least rate, all of the jump on a shell at 4 fm: {rate:.2e}/s; Borexino {allowed:.2e}/s from {N:.2e} nuclei; ratio {rate/allowed:.1e}")
rr = np.linspace(1e-18, R, 800); A = np.minimum.outer(rr, rr)**2/np.maximum.outer(rr, rr)**3*4*np.pi/5*(rr[1]-rr[0])**2*np.outer(rr, rr)**2
q = rr**4*(rr[1]-rr[0]); z = np.linalg.solve(A + 1e-14*np.trace(A)*np.eye(800), q)
print(f"   least self-energy found by minimising over 800 shells / shell formula: {1/(q @ z)/(4*np.pi/5/R**5):.3f}")
print(f"   neutrons idle in the jump would divide the rate by {4}: the rate assumes they move as the protons do")
Bd = B/5*1e60; Eg = 4.44; print(f"   decay rate of the state 1.22e9 E^5 B = {1.22e9*Eg**5*Bd:.1e}/s")

print("\n5. First clash, quick check")
K = 8*np.pi**2*G**2/c**3
H0 = 67.7e3/3.0857e22
for Om in (7.5e-10, 2.6e-10):
    ia = 12*np.pi**2*Om*(H0/(2*np.pi*25))**3; P = lambda a: hb**2*K*(2/3/ia)*45/(4*np.pi*a**5)
    print(f"   Omega {Om}: 1/alpha {ia:.1e}, heat at 3 A {P(3e-10):.0f}, at 1 A {P(1e-10):.1e}, a for 1e-10 W/kg {3e-10*(P(3e-10)/1e-10)**.2*1e6:.3f} um")
Pp = hb**2*K*2.78e55*45/(4*np.pi); print(f"   Pathfinder: {Pp/3e-10**5/1e-10:.0f} at 3 A, {Pp/1e-10**5/1e-10:.1e} at 1 A, safe above {(Pp/1e-10)**.2*1e9:.2f} nm")
