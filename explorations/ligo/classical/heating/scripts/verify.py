"""Checks behind REPORT.md. Runs in under a minute."""
import numpy as np
from math import pi, sqrt, log
from scipy.integrate import quad
from heating import *

ok = True
def check(name, got, want, tol):
    global ok
    good = abs(got / want - 1) < tol
    ok &= good
    print(f"{'ok ' if good else 'BAD'} {name}: {got:.6g} vs {want:.6g}")

print("1. Constants in the bounds")
# (a) ball: finite-difference minimiser in the space vanishing at r=1
n = 2000; r = np.linspace(0, 1, n + 1); h = 1 / n; rm = (r[1:] + r[:-1]) / 2
kf = 4 * pi * rm**2 / h
A = np.zeros((3, n)); A[1, :] += kf; A[1, 1:] += kf[:-1]; A[0, 1:] = -kf[:-1]; A[2, :-1] = -kf[:-1]
w = 4 * pi * r[:-1]**2 * h; w[0] = 4 * pi * (h / 2)**3 / 3
from scipy.linalg import solve_banded
m = solve_banded((1, 1), A, w)
check("least int|grad m|^2, ball", 1 / (w @ m), C_BALL, 1e-3)
# (b) rms: test function value and the attaining profile (1-r^2/3s^2)^2
R = sqrt(3.0); f = lambda r: (1 - r * r / 3)**2; df = lambda r: -4 * r / 3 * (1 - r * r / 3)
N = quad(lambda r: 4*pi*r*r*f(r), 0, R)[0]; s2 = quad(lambda r: 4*pi*r**4*f(r), 0, R)[0] / N
D = quad(lambda r: 4*pi*r*r*df(r)**2, 0, R)[0] / N**2
check("least int|grad m|^2, rms radius", D * s2**2.5, C_RMS, 1e-9)
rng = np.random.default_rng(1); worst = 9
for _ in range(300):                                  # random non-negative profiles
    q = rng.uniform(0, 3, 3); p = rng.uniform(.3, 2, 3); x = np.linspace(0, 14, 6001)
    g = sum(a * np.exp(-(x / b)**2) for a, b in zip(q, p))
    I = lambda y: np.trapezoid(4 * pi * x**2 * y, x)
    worst = min(worst, I(np.gradient(g, x)**2) / I(g)**2 * (I(x**2 * g) / I(g))**2.5)
ok &= worst > C_RMS
print(f"    300 random profiles: least constant {worst:.4f} > {C_RMS:.4f}")

print("2. Heating of a rigid body does not depend on its packet (exact density matrix, 1D)")
N1 = 256; L = 40.; dx = L / N1; x = (np.arange(N1) - N1 // 2) * dx; k = 2 * pi * np.fft.fftfreq(N1, dx)
prof = np.where(abs(x) < 2, 4 - x**2, 0); prof /= prof.sum() * dx
ac = np.fft.ifft(abs(np.fft.fft(prof))**2).real * dx           # autocorrelation
lam = 2 * (ac[0] - ac)                                          # int (m1-m2)^2
idx = (np.arange(N1)[:, None] - np.arange(N1)[None]) % N1
g1, dt, T = 0.3, 0.02, 1.0
grad2 = (k**2 * abs(np.fft.fft(prof))**2).sum() * dx / N1      # int |m'|^2
for sig in (0.6, 3.0):
    for trap in (0.0, 0.2):
        psi = np.exp(-x**2 / (4 * sig**2)); psi = psi / sqrt((psi**2).sum() * dx)
        rho = np.outer(psi, psi).astype(complex)
        dec = np.exp(-g1 * lam[idx] * dt) * np.exp(-1j * dt * trap * (x[:, None]**2 - x[None]**2) / 2)
        U = np.exp(-1j * dt * (k[:, None]**2 - k[None]**2) / 4)
        def energy():
            rk = np.fft.fft(np.fft.ifft(rho, axis=1), axis=0)
            return (np.diag(rk).real * k**2 / 2).sum() * dx + (np.diag(rho).real * trap * x**2 / 2).sum() * dx
        e0 = energy()
        for _ in range(int(T / dt)):
            for d in (U, None, U):
                if d is None: rho *= dec
                else: rho = np.fft.ifft(np.fft.fft(np.fft.fft(np.fft.ifft(rho, axis=1), axis=0) * d, axis=1), axis=0)
        check(f"packet {sig}, trap {trap}: dE/dt", (energy() - e0) / T, g1 * grad2, 2e-2)

print("3. Two bound, moving parts, random-field trajectories (a second method)")
n2 = 64; L2 = 32.; d2 = L2 / n2; y = (np.arange(n2) - n2 // 2) * d2; q = 2 * pi * np.fft.fftfreq(n2, d2)
m1, m2, spr, g2, dt, steps, runs = 3., 1., 1.5, 0.004, 0.05, 40, 500
def shape(w):
    s = np.exp(-y**2 / (2 * w * w)); return s / (s.sum() * d2)
f1, f2 = shape(1.2), shape(1.6); F1, F2 = np.fft.fft(np.fft.ifftshift(f1)), np.fft.fft(np.fft.ifftshift(f2))
X1, X2 = np.meshgrid(y, y, indexing='ij'); Q1, Q2 = np.meshgrid(q, q, indexing='ij')
Vb = spr * (X1 - X2)**2 / 2
psi0 = np.exp(-(m1 * X1 + m2 * X2)**2 / 60 - 0.55 * (X1 - X2)**2).astype(complex); psi0 /= np.linalg.norm(psi0)
kin = np.exp(-1j * dt * (Q1**2 / m1 + Q2**2 / m2) / 4)
def obs(p):
    w = abs(np.fft.fft2(p))**2; w /= w.sum()
    P2 = (w * (Q1 + Q2)**2).sum()
    return P2, (w * (Q1**2 / m1 + Q2**2 / m2) / 2).sum() + (abs(p)**2 * Vb).sum()
def overlap():                                                  # predicted 2 g <int |m'|^2>
    s1 = (q**2 * abs(F1)**2).sum() * d2 / n2
    s2 = (q**2 * abs(F2)**2).sum() * d2 / n2
    cr = np.fft.ifft(q**2 * F1 * np.conj(F2)).real * d2
    j = (np.arange(n2)[:, None] - np.arange(n2)[None]) % n2
    return s1, s2, cr[j]
s1, s2, cr = overlap(); pw = []; res = []
P0, E0 = obs(psi0)
for a in range(runs):
    p = psi0.copy(); acc = 0
    for _ in range(steps):
        p = np.fft.ifft2(np.fft.fft2(p) * kin)
        xi = rng.normal(size=n2) * sqrt(2 * g2 * dt / d2)
        c1 = np.fft.ifft(np.fft.fft(xi) * np.conj(F1)).real * d2
        c2 = np.fft.ifft(np.fft.fft(xi) * np.conj(F2)).real * d2
        acc += (abs(p)**2 * cr).sum() / steps
        p = p * np.exp(-1j * (m1 * c1[:, None] + m2 * c2[None] + dt * Vb))
        p = np.fft.ifft2(np.fft.fft2(p) * kin)
    pw.append(acc); res.append(obs(p))
res = np.array(res); T2 = steps * dt
pP = 2 * g2 * (m1**2 * s1 + m2**2 * s2 + 2 * m1 * m2 * np.mean(pw)); pE = g2 * (m1 * s1 + m2 * s2)
gP, gE = (res[:, 0].mean() - P0) / T2, (res[:, 1].mean() - E0) / T2
eP, eE = res[:, 0].std() / T2 / sqrt(runs), res[:, 1].std() / T2 / sqrt(runs)
for nme, a, e, b in (("d<P^2>/dt", gP, eP, pP), ("total dE/dt", gE, eE, pE)):
    good = abs(a - b) < 3.5 * e; ok &= good
    print(f"{'ok ' if good else 'BAD'} {nme}: {a:.4f} +- {e:.4f} vs {b:.4f}")
print(f"    centre gains {pP/2/(m1+m2):.4f}, inside gains {pE - pP/2/(m1+m2):.4f} (never negative)")
ok &= pE > pP / 2 / (m1 + m2)

print("4. Integrating out a noisy field, and feedback, never lowers the loss")
good = True
for _ in range(200):
    B = rng.normal(size=(6, 6)); A = B @ B.T + .1 * np.eye(6); S = rng.normal(size=(6, 6)); S = S + S.T
    a, b = rng.normal(size=(2, 6)); J = S @ (a - b)
    good &= J @ np.linalg.solve(A, J) >= 0
    cross = (S @ (a - b)) @ (a + b) / 2                         # feedback x record
    good &= abs(cross - (a @ S @ a - b @ S @ b) / 2) < 1e-9       # = Newtonian phase, no loss
ok &= good
print("ok " if good else "BAD", "200 random cases: extra loss >= 0, cross term is a pure phase")
# loss kernel (3 alpha-beta)/(4 alpha(alpha-3 beta)) (Delta m)^2/k^4 of 2605.05375 eq. (97), SI units
sec = lambda a: 0.75 * INV_ALPHA_LIGO * c**3 * M_RB / (2 * pi**2) * quad(
    lambda t: (15 * ((3 - t * t) * np.sin(t) - 3 * t * np.cos(t)) / t**5)**2, 1e-3, 60, limit=300)[0] / a
print(f"    metric-noise heating / decoherence heating at a=1 A (beta=0): {sec(1e-10)/power(1e-10):.1e}")

print("5. The lensing experiment")
v, S = lens_limit(120e-6); check("20 pK/s of 1407.6995 recovered from 120 um", v * 1e12, 20, 0.05)
print(f"    160 um -> {lens_limit(160e-6)[0]*1e12:.0f}, 198 um -> {lens_limit(198e-6)[0]*1e12:.0f}, "
      f"198 um with no width allowed for the start -> {lens_limit(198e-6, ideal=False)[0]*1e12:.0f} pK/s")

ekick = lambda a: 5.25 * hbar**2 / (M_RB * a * a)      # mean kick energy of the least-heating ball profile
print("6. Least rates at LIGO's floor, alpha-beta = %.2e" % G_MIN)
print("       a      J/s/atom   K/s(axis)  kicks/s   E/kick(kB K)  in 2.9 s   W/kg    x tweezer  x bulk(1e-10)")
for a in (5e-15, 1e-12, 1e-11, 1e-10, 3e-10, 1e-9, 3e-9):
    Λ = kick_rate(a)
    print(f"{a:9.0e} {power(a):11.1e} {temp_rate(a):10.1e} {Λ:10.1e} {ekick(a)/kB:10.1e} {2.9*Λ:12.1e} "
          f"{watt_per_kg(a):9.1e} {kick_rate(a, kc=KC)*T_TWEEZER:9.1e} {watt_per_kg(a)/BULK_RAW:9.1e}")
lo, hi = 1e-9, 1e-8
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if kick_rate(mid, kc=KC) * T_TWEEZER > 1 else (lo, mid)
print(f"    tweezer factor reaches 1 at a = {lo:.2e} m; one kick per 2.9 s at a = {(2.9*kick_rate(1.))**(1/3):.1e} m")
a = 1e-10; lim = 1.5 * kB * 130e-12
print(f"    naive pK/s factor at 1 A: {power(a)/lim:.1e}, but at that strength an atom is kicked "
      f"{lim/ekick(a)*2.9:.1e} times in 2.9 s, so the cloud can't test it")
kw = 5e-4 * M_RB / hbar                                        # 0.5 mm/s: still within about 1 mm after 1.8 s
print(f"    kicks small enough to stay in view (any layout, |m_k| <= M): at most {2*K*G_MIN*M_RB**2*kw**3/(6*pi**2):.0e} per second per atom")
for a in (1e-10, 3e-10):
    n = 2.9 * kick_rate(a)
    print(f"    a = {a:.0e}: {n:.0f} kicks in 2.9 s; loss must fall by {n/log(2):.0f} to keep half the atoms, {n/log(1000):.0f} to keep 1 in 1000")
print("    Pathfinder's own cap, no LIGO: scalar noise D >= (25/9)/(alpha-beta), D <= 1e-55 (2605.05375)")
for a in (1e-10, 3e-10):
    for nme, fac in (("solids", watt_per_kg(a) / BULK_RAW), ("tweezer", kick_rate(a, kc=KC) * T_TWEEZER)):
        print(f"      a = {a:.0e}, {nme}: D >= {25/9*fac/G_MIN:.1e}, over the cap by {25/9*fac/G_MIN/1e-55:.1e}")
s = sqrt(100 * a0**2 * me / M_RB + (4.3e-15)**2)
print(f"    rms route: electrons <r^2> sum 100 a0^2 -> s = {s:.2e} m, power >= {power(s, C=C_RMS):.1e} J/s")
for nme, a, fac in (("bulk 1 A", 1e-10, watt_per_kg(1e-10) / BULK_RAW), ("tweezer 1 A", 1e-10, kick_rate(1e-10, kc=KC) * T_TWEEZER)):
    print(f"    running needed, {nme}: strength ~ length^{np.log10(fac)/np.log10(c/25/a):.2f} from 25 Hz waves down")
print("ALL OK" if ok else "SOMETHING FAILED"); raise SystemExit(not ok)
