#!/usr/bin/env python3
"""Blind check: static and rotating response of positive media. D259, 29 December 2026.

H = H0 - sum_a J_a O_a, O = (h_00, h_0i), J = (T^00/2, T^0i).  Units c = 1.
 A  3D gapless local lattice (harmonic): sign, 1/r tail, precession sense; quantum sum rule
 B  lattice Maxwell medium with a Gauss constraint, coupled to conserved current
 C  strongly anharmonic gapless 3D medium that violates T and P: non-perturbative bound
 D  gapped positive local medium whose tail has the GR sign, and the contact term it must carry
 E  GR value: linearised Einstein operator solved in k space, and exact Kerr
 F  comparison with GP-B, LARES and alpha_1 (numbers from the arXiv papers cited in BLIND-SPIN.md)
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(259)
ok = []
def check(name, cond, info=""):
    ok.append(bool(cond)); print(f"[{'PASS' if cond else 'FAIL'}] {name}  {info}")

def grid(L):
    x = np.arange(L) - L // 2
    return np.meshgrid(x, x, x, indexing="ij")
def lap(L):                       # eigenvalues of minus the lattice Laplacian
    k = 2 * np.pi * np.fft.fftfreq(L)
    s = 4 * np.sin(k / 2) ** 2
    return s[:, None, None] + s[None, :, None] + s[None, None, :]
def fwd(f, a): return np.roll(f, -1, a) - f
def bwd(f, a): return f - np.roll(f, 1, a)
def ccurl(v):                     # centred curl
    d = lambda f, a: (np.roll(f, -1, a) - np.roll(f, 1, a)) / 2
    return np.array([d(v[2], 1) - d(v[1], 2), d(v[0], 2) - d(v[2], 0), d(v[1], 0) - d(v[0], 1)])

print("A. Harmonic gapless lattice medium")
L = 128; X, Y, Z = grid(L); R = np.sqrt(X**2 + Y**2 + Z**2)
rho = (R <= 5.5).astype(float); Om = 1e-2
J = np.array([-Om * Y * rho, Om * X * rho, 0 * X])          # T^0i = rho v^i, L along +z
S = np.sum(X * J[1] - Y * J[0])                             # angular momentum
K = lap(L); K[0, 0, 0] = np.inf
solve = lambda f, M2=0.0: np.fft.ifftn(np.fft.fftn(f) / (K + M2)).real
h00, h0 = solve(rho / 2), np.array([solve(j) for j in J])
check("A1 <h_00 T^00> > 0 (attraction, clocks slow)", np.sum(h00 * rho) > 0)
r = np.arange(12, 25); c = L // 2
u = h00[c + r, c, c]; A = np.vstack([1 / r, np.ones(len(r)), r.astype(float)**2]).T   # tail + box
q = np.linalg.lstsq(A, u, rcond=None)[0][0] * 4 * np.pi / (rho.sum() / 2)
check("A2 static tail is 1/r with positive residue", abs(q - 1) < 0.02, f"4 pi r h/Q = {q:.4f}")
check("A3 sum h_0i T^0i > 0 (GR: negative)", np.sum(h0 * J) > 0)
B = ccurl(h0); z = 14
# continuum: h_0i = C V_i, C = 1/(4 pi); V = S x r/(2 r^3); on axis curl h = C S/z^3
ratio = B[2][c, c, c + z] / (S / (4 * np.pi) / z**3)
check("A4 on-axis dipole curl", abs(ratio - 1) < 0.05, f"lattice/continuum = {ratio:.3f}")
print(f"    on-axis gyroscope Omega = -curl(h)/2 = {-B[2][c, c, c+z]/2:+.2e} (body spin +): opposite to GR")
# quantum sum rule on a small lattice: diagonalise the coupled oscillators, sum over excited states
n = 6; idx = np.arange(n**3).reshape(n, n, n); D = np.zeros((n**3, n**3))
for a in range(3):
    j = np.roll(idx, -1, a).ravel(); i = idx.ravel()
    np.add.at(D, (i, i), 1); np.add.at(D, (j, j), 1); np.add.at(D, (i, j), -1); np.add.at(D, (j, i), -1)
w2, U = np.linalg.eigh(D); w = np.sqrt(w2[1:]); U = U[:, 1:]
src = rng.normal(size=n**3); src -= src.mean(); a = U.T @ src
for T in (0.0, 0.7):
    nb = 0 if T == 0 else 1 / np.expm1(w / T)               # Kubo static susceptibility, mode by mode
    chi = np.sum(2 * a**2 / (2 * w) * ((nb + 1) - nb) / w)  # emission minus absorption
    check(f"A5 quantum response at T={T} equals classical inverse, positive",
          chi > 0 and np.isclose(chi, src @ np.linalg.pinv(D) @ src))

print("B. Lattice Maxwell medium (Gauss constraint, div E = 0)")
Lb = 48; Xb, Yb, Zb = grid(Lb); M = (Xb**2 + Yb**2 + Zb**2 <= 20.5) * Om
def curl_b(m): return np.array([bwd(m[2], 1) - bwd(m[1], 2), bwd(m[0], 2) - bwd(m[2], 0), bwd(m[1], 0) - bwd(m[0], 1)])
def curl_f(m): return np.array([fwd(m[2], 1) - fwd(m[1], 2), fwd(m[0], 2) - fwd(m[2], 0), fwd(m[1], 0) - fwd(m[0], 1)])
Jb = curl_b(np.array([0 * M, 0 * M, M]))                    # exactly conserved loop current
Kb = lap(Lb); Kb[0, 0, 0] = np.inf
Ab = np.array([np.fft.ifftn(np.fft.fftn(j) / Kb).real for j in Jb])
check("B1 field equation curl curl A = J holds", np.abs(curl_b(curl_f(Ab)) - Jb).max() < 1e-12)
check("B2 gauge-invariant sum A.J > 0", np.sum(Ab * Jb) > 0)

print("C. Anharmonic, T- and P-violating, gapless medium (classical ground state)")
Lc = 14; Xc, Yc, Zc = grid(Lc)
rad = np.sqrt(Xc**2 + Yc**2); cone = ((Zc >= -3) & (Zc <= 2) & (rad <= 3.6 - 0.6 * (Zc + 3))).astype(float)
g, b = 1.0, 0.2           # energy s/2 + g s^2/4 + b s (grad phi . curl A) >= 0 since b < g/(2 sqrt 2)
def bwdT(f, a): return -fwd(f, a)                           # adjoint of bwd is -fwd
def energy(v, src):
    F = v.reshape(4, Lc, Lc, Lc); d = np.array([[fwd(F[m], a) for a in range(3)] for m in range(4)])
    s = (d**2).sum((0, 1)); G = d[0]
    C = np.array([d[3, 1] - d[2, 2], d[1, 2] - d[3, 0], d[2, 0] - d[1, 1]]); p = (G * C).sum(0)
    E = np.sum(s / 2 + g * s**2 / 4 + b * s * p) - np.sum(src * F)
    P = d * (1 + g * s + 2 * b * p); bs = b * s
    P[0] += bs * C
    P[3, 1] += bs * G[0]; P[2, 2] -= bs * G[0]; P[1, 2] += bs * G[1]
    P[3, 0] -= bs * G[1]; P[2, 0] += bs * G[2]; P[1, 1] -= bs * G[2]
    grad = -sum(np.array([bwd(P[m, a], a) for m in range(4)]) for a in range(3)) - src
    return E, grad.ravel()
def ground(src):
    best = None
    for s0 in (0.0, 0.5):
        x = minimize(energy, s0 * rng.normal(size=4 * Lc**3), (src,), jac=True, method="L-BFGS-B",
                     options=dict(maxiter=4000, maxfun=5000, ftol=1e-15, gtol=1e-7, maxcor=30))
        if best is None or x.fun < best.fun: best = x
    F = best.x.reshape(4, Lc, Lc, Lc); return best.fun, F - F.mean((1, 2, 3), keepdims=True), np.abs(best.jac).max()
v0 = rng.normal(size=4 * Lc**3); e = rng.normal(size=v0.size); s0 = 0 * v0.reshape(4, Lc, Lc, Lc)
num = (energy(v0 + 1e-5 * e, s0)[0] - energy(v0 - 1e-5 * e, s0)[0]) / 2e-5
check("C0 gradient of energy correct", np.isclose(num, energy(v0, s0)[1] @ e, rtol=1e-6))
def sources(q, w): # q: T^00/2 amplitude, w: rotation rate
    t = q * (cone - cone.mean()); rot = w * np.array([-Yc * cone, Xc * cone, 0 * cone])
    rot -= rot.mean((1, 2, 3), keepdims=True); return np.array([t, *rot]), np.array([0 * t, *rot])
for q, w_ in ((0.5, 0.05), (2.0, 0.5), (5.0, 3.0)):
    s1, d1 = sources(q, w_); s2, _ = sources(q, -w_)
    E1, F1, g1 = ground(s1); E2, F2, g2 = ground(s2)
    gap = np.sum((F1 - F2) * d1); p1, p2 = np.sum(F1 * d1), np.sum(F2 * -d1)
    lin = 2 * np.sum(d1[1:] * np.array([np.fft.ifftn(np.fft.fftn(f) / np.where(lap(Lc) > 0, lap(Lc), np.inf)).real for f in d1[1:]]))
    check(f"C1 q={q}, spin={w_}: sum (h[+]-h[-]).T_spin > 0", gap > 0,
          f"{gap:.4g}; nonlinear/linear={gap/lin:.3f}; h[+].T={p1:.4g}, h[-].T_-={p2:.4g}; grad<{max(g1,g2):.0e}")

print("D. Gapped local medium S_ij with O_i = g d_j S_ij: chi = g^2 k^2/(k^2+m^2)")
m = 0.25; gd = 1.0; hD = np.array([gd**2 * (j - m**2 * solve(j, m**2)) for j in J])
check("D1 total response still positive", np.sum(hD * J) > 0)
BD = ccurl(hD)[2][c, c, c + 14]
check("D2 but outside the body the sign is the GR one", BD < 0 < B[2][c, c, c + 14], f"curl h on axis = {BD:.2e}")
print("    tail strength Z = g^2 m^2, contact term = Z/m^2: a GR-sign tail of range lam needs contact >= Z lam^2")
G_, c_ = 6.674e-11, 2.998e8
for nm, dens in (("Earth mean density", 5514.), ("2.3e17 kg/m^3", 2.3e17)):
    print(f"    contact makes transverse inertia of matter negative if range > c/sqrt(16 pi G rho) = "
          f"{c_/np.sqrt(16*np.pi*G_*dens):.2e} m  ({nm})")

print("E. General relativity, independently")
eta = np.diag([-1., 1, 1, 1]); pairs = [(i, j) for i in range(4) for j in range(i, 4)]
def einstein(h, k):               # linearised G_mn for h exp(ikx), indices down
    ku = eta @ k; tr = np.trace(eta @ h); k2 = k @ ku; hk = h @ ku
    Ric = 0.5 * (-np.outer(k, hk) - np.outer(hk, k) + k2 * h + np.outer(k, k) * tr)
    return Ric - 0.5 * eta * np.trace(eta @ Ric)
k = np.array([0, .3, -.7, .5]); k2 = k @ k; op = np.zeros((10, 10))
for col, (i, j) in enumerate(pairs):
    h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1; Gm = einstein(h, k); op[:, col] = [Gm[p] for p in pairs]
v = np.cross(k[1:], [1., 2, 0]); Td = np.zeros((4, 4)); Td[0, 0] = 1; Td[0, 1:] = Td[1:, 0] = -v
sol, *_ = np.linalg.lstsq(op, np.array([8 * np.pi * Td[p] for p in pairs]), rcond=None)
h = np.zeros((4, 4))
for s_, (i, j) in zip(sol, pairs): h[i, j] = h[j, i] = s_
check("E0 Einstein equation solved", np.allclose(einstein(h, k), 8 * np.pi * Td))
CG = (h[0, 1:] @ v) / (v @ v) * k2 / (4 * np.pi)
check("E1 GR: h_0i = C V_i with C = -4", np.isclose(CG, -4), f"C = {CG:.6f}; h_00 = {h[0,0]*k2/(4*np.pi):.4f} U")
def kerr_gtphi(r, th, Mk=1., a=0.5): return -2 * Mk * a * r * np.sin(th)**2 / (r**2 + a**2 * np.cos(th)**2)
rr, th = 1e4, 1.1; Vphi = 0.5 * 0.5 * np.sin(th)**2 / rr    # V_phi = J sin^2/(2r), covariant component
check("E2 exact Kerr far field gives -4", abs(kerr_gtphi(rr, th) / Vphi + 4) < 1e-6)
JE, rG, dec = 5.86e33, 6.3710e6 + 6.42e5, np.radians(16.84)
mas = np.degrees(G_ * JE / (2 * c_**2 * rG**3)) * 3.6e6 * 3.15576e7 * np.cos(dec)
check("E3 GP-B frame-dragging size", abs(mas - 39.2) < 1.0, f"{mas:.1f} mas/yr; quoted GR magnitude 39.2")

print("F. Data: mu = (1+gamma+alpha1/4)/2 = -C/4; positive medium needs mu <= 0, alpha1 <= -4(1+gamma)")
print(f"    GP-B  mu = {37.2/39.2:.3f} +- {7.2/39.2:.3f}: mu=0 is {37.2/7.2:.1f} sigma away")
for s_ in (.02, .04): print(f"    LARES mu = 0.9910 +- {s_}: mu=0 is {0.991/s_:.0f} quoted errors away")
print(f"    alpha1 <= -8 at gamma=1; quoted 95% strong-field range (-3.5e-5, +3.3e-5)")
print(f"\n{sum(ok)}/{len(ok)} checks passed"); raise SystemExit(not all(ok))
