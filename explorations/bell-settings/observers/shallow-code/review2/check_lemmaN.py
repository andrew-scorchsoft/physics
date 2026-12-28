"""Lemma N of SHALLOW.md (T4), tested independently of its proof.
Units with [x,p]=i (the case j=1; the general case is a rescaling q=sqrt(j)(x,p), v'=v/j).
Claim: || W * N(0, v' I_2) ||_{L1} <= max(1, 1/(2v')) for every density matrix.
Wigner function computed from wave functions, smoothed by FFT convolution on a grid."""
import numpy as np
from numpy.polynomial.hermite import hermval
from math import factorial, pi, sqrt
rng = np.random.default_rng(4)
L = 9.0; N = 241
x = np.linspace(-L, L, N); dx = x[1]-x[0]
def herm_fn(n, t):
    c = np.zeros(n+1); c[n] = 1
    return hermval(t, c)*np.exp(-t**2/2)/sqrt(2**n*factorial(n)*sqrt(pi))
def wigner(c):
    # W(x,p) = 1/pi int psi(x+y) psi*(x-y) e^{-2ipy} dy
    y = x/2  # spacing dx/2 keeps x+-y inside a slightly larger range
    X, Y = np.meshgrid(x, y, indexing='ij')
    psi = lambda t: sum(cn*herm_fn(n, t) for n, cn in enumerate(c))
    R = psi(X+Y)*np.conj(psi(X-Y))
    E = np.exp(-2j*np.outer(y, x))  # (y, p)
    return (R @ E).real*(y[1]-y[0])/pi   # rows x, cols p
def smooth(W, v):
    k = np.fft.fftfreq(N, d=dx)*2*pi
    KX, KP = np.meshgrid(k, k, indexing='ij')
    return np.real(np.fft.ifft2(np.fft.fft2(W)*np.exp(-v*(KX**2+KP**2)/2)))
states = {'fock3': np.eye(6)[3], 'fock5': np.eye(6)[5]}
for t in range(3):
    c = rng.normal(size=6)+1j*rng.normal(size=6); states[f'rand{t}'] = c/np.linalg.norm(c)
for name, c in states.items():
    W = wigner(c)
    out = [f"{name}: int W={W.sum()*dx*dx:.4f}"]
    for v in [0.05, 0.1, 0.25, 0.4, 0.5, 1.0]:
        l1 = np.abs(smooth(W, v)).sum()*dx*dx
        out.append(f"v'={v}: L1={l1:.3f} bound={max(1,1/(2*v)):.2f}")
    print("; ".join(out))
