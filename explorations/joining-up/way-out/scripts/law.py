"""The escape law for the average pull, and the checks on it.

F = F_Einstein(p) * g(p),  g = g1(p^2) * g2(u.p),   p^2 = k^2 - w^2,  w = -u.p (cosmic frame)
  step(h; n, m) = h^n * sum_{j<m} C(n-1+j, j) (1-h)^j      -> 1 - O((1-h)^m) as h -> 1,  O(h^n) as h -> 0
  g1 = step(kap/(kap + sqrt(p^2)); n1, m1)      relativistic, softens below 1/kap
  g2 = step(1/(1 - i w tau); n2, m2)            a clock filter in the cosmic frame
m2 = 1 is the plain delay 1/(1-i w tau)^n2.  Default (n1,m1,n2,m2) = (6,3,4,2): g2 = (1-5x)/(1-x)^5 with x = i w tau.

(n2 in step is the fall-off power; the denominator power is n2+m2-1.)
"""
import numpy as np
from math import comb
def step(h, n, m): return h**n*sum(comb(n-1+j, j)*(1-h)**j for j in range(m))
def g1(p2, kap, n=6, m=3):
    """p2 complex, off the negative axis (for w>0 on the cut use p2 - i0)"""
    return step(kap/(kap+np.sqrt(np.asarray(p2, complex))), n, m)
def g2(w, tau, n=4, m=2): return step(1/(1-1j*np.asarray(w, complex)*tau), n, m)
def on_cut(s, w, kap, tau, a=(6, 3, 4, 2)):
    """g at timelike future p, mass squared s, energy w"""
    return step(kap/(kap-1j*np.sqrt(s)), a[0], a[1])*g2(w, tau, a[2], a[3])
if __name__ == "__main__":
    rng = np.random.default_rng(1)
    x = 1e-3
    print("CHECK 0. closed form of the default filter: |step - (1-5x)/(1-x)^5| =", abs(g2(.7, 1.)-(1-3.5j)/(1-.7j)**5))
    print("  low-frequency expansion, g2-1 over (w tau)^2 (should be 10):", (g2(x, 1.)-1)/x**2, "; Im part over (w tau)^3:", (g2(x, 1.)-1).imag/x**3)
    print("  largest |g2| on the real axis: %.3f (m2=2), plain delay %.3f" % (abs(g2(np.geomspace(1e-3, 1e2, 200001), 1.)).max(), abs(g2(np.geomspace(1e-3, 1e2, 2001), 1., 4, 1)).max()))

    print("\nCHECK 1 (algebra, all frames at once). Forward tube: p = a + i b, b inside the forward cone.")
    N = 10**6; a = rng.normal(size=(N, 4))*10**rng.uniform(-3, 3, (N, 1)); b = rng.normal(size=(N, 4))*10**rng.uniform(-3, 3, (N, 1))
    b[:, 0] = np.linalg.norm(b[:, 1:], axis=1)*(1+10**rng.uniform(-6, 2, N))
    p = a+1j*b; p2 = (p[:, 1:]**2).sum(1)-p[:, 0]**2; Q = np.sqrt(p2)
    print("  least Re sqrt(p^2)/|sqrt(p^2)| = %.1e (>0: p^2 never on the cut)" % (Q.real/abs(Q)).min())
    print("  least Re(1 - i w tau) = %.6f (>=1: no pole).  largest |h1| = %.6f, |h2| = %.6f" % ((1-1j*p[:, 0]).real.min(), abs(1/(1+Q)).max(), abs(1/(1-1j*p[:, 0])).max()))

    print("\nCHECK 2 (independent, brute-force Fourier). Response in a frame moving at speed v to a point flash, 1+1 dims.")
    print("  Kernel of g1(p^2) g2(w) / (p^2 + M^2) in (t', x'), summed on a contour w = u + i eta; share of |K| outside the light cone")
    for v in (0., .6, .95):
        L, n = 40., 1024; dx = L/n; eta = .4                      # damping factor e^{-eta t} removed at the end
        k = 2*np.pi*np.fft.fftfreq(n, dx); W, K = np.meshgrid(k+1j*eta, k, indexing='ij')
        ga = 1/np.sqrt(1-v*v); wc = ga*(W+v*K)                                  # energy in the cosmic frame
        P2 = K**2-W**2
        f = g1(P2, 2.)*g2(wc, .5)/(P2+1.)
        # K(t,x) = int dw dk/(2pi)^2 e^{-iwt+ikx} f
        kt = np.fft.ifft(np.fft.fft(f, axis=0), axis=1)/L*n/L                 # e^{-iwt} over w, e^{+ikx} over k
        t = np.arange(n)*dx; X = np.where(np.arange(n) < n//2, np.arange(n), np.arange(n)-n)*dx
        T = np.where(t < L/2, t, t-L); Kx = (kt*np.exp(eta*T)[:, None])
        TT, XX = np.meshgrid(T, X, indexing='ij'); A = abs(kt)
        out = (abs(XX) > TT+3*dx) & (abs(XX) < L/2-2) & (TT > -L/4)
        inn = (abs(XX) <= TT) & (TT > 0)
        print(f"   v={v:4.2f}: largest |K| inside {A[inn].max():.2e}, outside {A[out].max():.1e}; late/early growth inside |K e^(eta t)|: t=5:{abs(Kx[int(5/dx)]).max():.1e} t=10:{abs(Kx[int(10/dx)]).max():.1e} t=18:{abs(Kx[int(18/dx)]).max():.1e}")
    print("   control: a spatial Gaussian smear exp(-k^2) in place of g2 (not causal)")
    f = np.exp(-K**2)/(P2+1.); kt = np.fft.ifft(np.fft.fft(f, axis=0), axis=1); A = abs(kt)
    print(f"   largest inside {A[inn].max():.2e}, outside {A[out].max():.1e}")

    print("\nCHECK 3. Positivity with the least noise: M = D = |F|/2.")
    F = rng.normal(size=1000)+1j*rng.normal(size=1000); worst = 1
    for f in F[:200]:
        M = D = abs(f)/2
        # glow/PROOF.md section 2: positivity needs 4 M D >= |F|^2, that is this 2x2 matrix >= 0
        C = np.array([[M, f/2], [np.conj(f)/2, D]]); worst = min(worst, np.linalg.eigvalsh(C).min()/abs(f))
    print("  least eigenvalue of [[M, F/2],[F*/2, D]] over |F|: %.1e (0 = just allowed)" % worst)
