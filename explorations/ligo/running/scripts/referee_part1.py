"""Referee's checks of PROOF.md, written from that file and the papers only."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np
from scipy import integrate, optimize, constants as sc

G, c, hbar, pi = sc.G, sc.c, sc.hbar, np.pi
K = 8 * pi**2 * G**2 / c**3
H0 = 2.20e-18
RH = c / H0
rng = np.random.default_rng(1)


def lemma1():
    print("== Lemma 1: overlap of two coloured Gaussian noises, matrix against spectrum")
    n = 512
    w = 2 * pi * np.fft.fftfreq(n)
    N = 0.3 + 2 / (1 + (w / 0.4) ** 2) + 3 * np.exp(-((abs(w) - 1.5) / 0.05) ** 2)
    t = np.arange(n)
    row = np.fft.ifft(4 * N).real            # <xi xi> = 4 N
    C = row[(t[:, None] - t[None]) % n]
    dT = np.exp(-((t - n / 2) / 9.0) ** 2) * np.cos(1.3 * t)
    s = 16 * pi * dT                         # shift, G = c = 1
    exact = s @ np.linalg.solve(C, s) / 8
    spec = 8 * pi**2 * np.sum(abs(np.fft.fft(dT)) ** 2 / N) / n
    print(f"  -log overlap: matrix {exact:.6f}  K|dT|^2/N {spec:.6f}")
    # non-stationary noise: only the matrix form survives, and it isn't K|dT|^2/N(w)
    amp = 1 + 0.9 * np.sin(2 * pi * t / n * 3)
    C2 = amp[:, None] * C * amp[None]
    print(f"  noise with a changing strength: matrix {s @ np.linalg.solve(C2, s) / 8:.4f}"
          f"  using the time-averaged spectrum {spec / np.mean(amp**2):.4f}")
    # Heavy-ended or bounded noise at finite dT
    x = np.linspace(-60, 60, 400001)
    for name, p in (("Laplace", lambda y: np.exp(-abs(y) * 2**.5) / 2**.5),
                    ("two narrow peaks", lambda y: (np.exp(-(y - 1)**2 / .002) + np.exp(-(y + 1)**2 / .002)) / 2 / (.002 * pi)**.5)):
        for d in (0.02, 2.0):
            bc = integrate.trapezoid(np.sqrt(p(x - d / 2) * p(x + d / 2)), x)
            print(f"  {name}, unit variance, shift {d}: -log overlap {-np.log(max(bc, 1e-300)):.4g}  Gaussian d^2/8 = {d*d/8:.4g}")


def tt(M, n):
    P = np.eye(3) - np.outer(n, n)
    A = P @ M @ P
    return A - P * np.trace(A) / 2


def lemma2():
    print("== Lemma 2 constants")
    M = rng.normal(size=(3, 3)); M = M + M.T; M -= np.eye(3) * np.trace(M) / 3
    n = rng.normal(size=(40000, 3)); n /= np.linalg.norm(n, axis=1)[:, None]
    r = np.mean([np.sum(tt(M, q)**2) for q in n]) / np.sum(M**2)
    print(f"  TT share of a traceless tensor: {r:.4f} (2/5)")
    v = np.diag([0, 0, 1.0])
    print(f"  TT share of rho v v: {np.mean([np.sum(tt(v, q)**2) for q in n]):.4f} (4/15 = {4/15:.4f})")
    w, Q = 2e16, 1e-50
    u = w / c
    # Im R = 8 pi G/hbar * pi delta(k^2-u^2); delta -> delta(k-u)/2u
    imR = 4 * pi * u**2 / (2 * pi)**3 * 8 * pi**2 * G / hbar / (2 * u) * .4 * (u**2 / 2)**2 * Q**2
    A = 2 * G / (5 * hbar * c**5) * w**5 * Q**2
    print(f"  Im R part / (A/2) = {imR/(A/2):.6f}")
    coef = 4 * pi / (2 * pi)**3 * 2 * .4 / 4
    print(f"  coefficient of K g u^4 k^2/N: {coef:.6f}, 1/(10 pi^2) = {1/(10*pi**2):.6f}")


def toy():
    print("== Toy: oscillator from its ground state, read by a classical record with coloured noise n,")
    print("   back-kick spectrum S_f = hbar^2/(4 S_n) at each w (a pure Gaussian state of the pair [n,f]=i hbar)")
    m = w0 = h = 1.0
    dt, nt, ntraj = 0.05, 2**14, 3000
    w = 2 * pi * np.fft.rfftfreq(nt, dt)
    for lab, Sn in (("white", 0 * w + 25.0), ("quiet dip in n at w0", 25 * (1 - .8 * np.exp(-((w - 1) / .15)**2))),
                    ("loud peak in n at w0", 25 * (1 + 4 * np.exp(-((w - 1) / .15)**2)))):
        Sf = h**2 / (4 * Sn)
        E = np.zeros(nt // 2); done = 0
        while done < ntraj:
            b = 250
            z = np.fft.irfft(np.fft.rfft(rng.normal(size=(b, nt)), axis=1) * np.sqrt(Sf / dt), n=nt, axis=1)
            tt_ = np.arange(nt // 2) * dt
            a = np.cumsum(z[:, :nt // 2] * np.exp(-1j * w0 * tt_), axis=1) * dt
            E += (abs(a)**2 / (2 * m)).sum(0); done += b
        E /= ntraj
        T = tt_[-1]
        rate = E[-2000:].mean() / tt_[-2000:].mean()
        S0 = np.interp(w0, w, Sf)
        print(f"   {lab}: energy gain rate {rate:.5f}; golden rule hbar w0 * S_f(w0)|x01|^2/hbar^2 = {S0/(2*m):.5f}; white value {h**2/4/25/2:.5f}")


def energy_growth():
    print("== F_t and the bracket in Theorem 1")
    t = 200.0
    F = lambda x: np.sin(x * t / 2)**2 * 2 / (pi * t * x**2)
    x = np.linspace(-400, 400, 8000001) + 1e-7
    print(f"  integral of F_t = {integrate.trapezoid(F(x), x):.5f}")
    u = 1.0; t = 1e4
    for kmax in (2, 10, 100, 1000):
        near = 40 / t
        def f(k): return k**2 * np.sqrt(2 / (pi * t)) * abs(np.sin((u - k) * t / 2)) / abs(u - k)
        k1 = np.linspace(u - near, u + near, 200001) + 1e-12
        s = integrate.trapezoid(f(k1), k1)
        g = lambda k: k**2 * np.sqrt(2 / (pi * t)) * (2 / pi) / abs(u - k)
        s += integrate.quad(g, 0, u - near, limit=500)[0]
        s += integrate.quad(g, u + near, 2, limit=500)[0]
        if kmax > 2: s += integrate.quad(g, 2, kmax, limit=500)[0]
        print(f"  k up to {kmax:5d} u: sqrt(t) * bracket = {s*t**.5:.3e}")


def thm2():
    print("== Theorem 2: slowest growth found.  N = |x| ln(e+1/|x|)^1.5 has a finite integral of 1/N near 0")
    N = lambda x: x * np.log(np.e + 1 / x)**1.5
    s = np.linspace(np.log(1e-60), 0, 400001)
    x = np.exp(s)
    cum = integrate.cumulative_trapezoid((x / N(x)), s, initial=0)
    print(f"  integral of 1/N from 1e-60 to 1: {cum[-1]:.4f}; from 1e-60 to 1e-30: {np.interp(np.log(1e-30), s, cum):.4f}")
    for tau in (1e2, 1e10, 1e20, 1e34):
        k = np.where(x * tau < 20, np.sin(np.minimum(x * tau, 20))**2, .5)
        print(f"  tau = {tau:.0e}: wave energy {integrate.trapezoid(N(x) * k / x**2 * x, s):.4g}")


def thm3():
    print("== Theorem 3")
    C = lambda y: (2 * pi)**1.5 * np.exp(-.5) / 3 * y**4 * np.exp(1 / (2 * y * y)) / (1 - 1 / (3 * y * y))
    r = optimize.minimize_scalar(C, bounds=(.6, 3), method="bounded")
    J = 2 * pi**2 / r.fun
    print(f"  best b/a = {r.x:.4f}, C = {r.fun:.4f} a^4, J >= {J:.4f}/a^4")
    k = np.linspace(0, 4000, 4000001)[1:]
    # real shapes, a = 1: uniform ball has a divergent J, a smooth bump doesn't
    rr = np.linspace(0, 1, 2001)
    kk = np.linspace(1e-3, 150, 3000)
    for p in (3, 4, 6, 10):
        rho = (1 - rr**2)**p; M = integrate.simpson(rho * rr**2, x=rr)
        s = np.array([integrate.simpson(rho * rr**2 * np.sinc(q * rr / pi), x=rr) for q in kk]) / M
        print(f"  shape (1-r^2)^{p}: J a^4 = {integrate.simpson(kk**3 * abs(s), x=kk):.1f}")
    pre = RH**3 / (6 * pi**2) * (2 / 3) * hbar**2 * K / (2 * pi**2)
    for a in (5e-12, 1e-11, 2e-11, 1e-10):
        q = pre * (J / a**4)**2 / 1e-11
        print(f"  a = {a:.0e} m, P = 1e-11 W/kg: q >= {q:.2e};  waves only, v = 370 km/s: {q*1.5*4/15*(3.7e5/c)**4:.2e}")


if __name__ == "__main__":
    print(f"K = {K:.4e}, R_H = {RH:.4e}")
    for f in (lemma1, lemma2, toy, energy_growth, thm2, thm3):
        f()
