"""Second method: evolve a scalar field on a 1+1 lattice under random noise and count particles.

H = free field + (1/2) xi(t,x) chi^2. Compare with (1/2) sum_{p1,p2} S(E1+E2)/(4 E1 E2 L^2) pairs per length and time.
Noise is white on each slice. It's white in time too, or smeared by a clock of width sigma.
"""
import numpy as np

rng = np.random.default_rng(7)
a, m, D0, dt = 1.0, 0.6, 5e-4, 0.05


def run(N, sigma, T, reps):
    L, k = N * a, 2 * np.pi * np.fft.fftfreq(N, a)
    E = np.sqrt(m**2 + (2 / a * np.sin(k * a / 2)) ** 2)
    x = a * np.arange(N)
    S = lambda w: D0 * np.exp(-(sigma * w) ** 2 / 2)
    theory = 0.5 * (S(E[:, None] + E[None]) / (4 * E[:, None] * E[None])).sum() / L**2
    pw = np.exp(1j * np.outer(x, k)) / np.sqrt(N * a)           # modes: chi = sum u_k a_k + h.c.
    lap = lambda u: (np.roll(u, 1, 1) + np.roll(u, -1, 1) - 2 * u) / a**2
    nt = int(T / dt)
    w = 2 * np.pi * np.fft.rfftfreq(nt, dt)
    out = []
    for _ in range(reps):
        batch = 16
        xi = rng.normal(size=(nt, batch, N)) * np.sqrt(D0 / (a * dt))
        if sigma:
            xi = np.fft.irfft(np.fft.rfft(xi, axis=0) * np.exp(-(sigma * w) ** 2 / 4)[:, None, None], nt, axis=0)
        u = np.broadcast_to(pw / np.sqrt(2 * E), (batch, N, N)).copy()
        v = np.broadcast_to(-1j * np.sqrt(E / 2) * pw, (batch, N, N)).copy()
        rec = []
        for t in range(nt):
            u += dt / 2 * v
            v += dt * (lap(u) - m**2 * u - xi[t][:, :, None] * u)
            u += dt / 2 * v
            if t in (nt // 4, 3 * nt // 4):
                P = pw.conj().T * a
                uk, vk = P @ u, P @ v
                b = np.sqrt(E / 2)[:, None] * uk - 1j / np.sqrt(2 * E)[:, None] * vk   # part that has become a+
                rec.append((abs(b) ** 2).sum((1, 2)))
        out.append((rec[1] - rec[0]) / (T / 2) / L / 2)          # two particles to a pair
    out = np.concatenate(out)
    return theory, out.mean(), out.std() / np.sqrt(len(out))


for sigma in (0.0, 0.4, 0.8):
    th, r, e = run(24, sigma, 60.0, 24)
    print(f"sigma = {sigma}: pairs per length and time, formula {th:.3e}, field evolution {r:.3e} +- {e:.1e}")
print("White noise, finer lattices (length 12, noise strength fixed): the rate has no limit")
for N in (12, 48, 192, 768):
    aa = 12 / N
    k = 2 * np.pi * np.fft.fftfreq(N, aa)
    E = np.sqrt(m**2 + (2 / aa * np.sin(k * aa / 2)) ** 2)
    print(f"   spacing {aa:.4f}: 1+1 rate/D0 = {0.5 * ((1 / (2 * E)).sum() / 12) ** 2:.3f}  (grows as log^2 here, as W^4 in 3+1)")
