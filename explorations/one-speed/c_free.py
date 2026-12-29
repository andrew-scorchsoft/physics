"""D269 builder, part 1: how local is H = -ln T for free fields on an equal-step lattice?
Lattice units (a = 1). Nothing here is a fit to data; every printed rate has a predicted partner.
 A  one-mode check of H = (A pi^2 + B phi^2)/2 with A = E/sinh E, B = E sinh E, two ways
 B  3+1 scalar: fall-off of A(x), B(x) against E(x) (the coupling between a^dag(x), a(y))
 C  3+1 Wilson fermion (r = 1): fall-off of the 4x4 matrix h(x) = -ln t
 D  counterexample: extra diagonal links, positivity of T about to fail, H loses locality
"""
import numpy as np
from scipy.linalg import expm, logm
np.set_printoptions(precision=5, suppress=True)

def AB(c):                       # A, B as functions of c = cosh E (smooth at c = 1)
    E = np.arccosh(c); s = np.sqrt(c*c-1)
    r = np.where(E > 1e-6, E/np.where(s > 0, s, 1), 1.0)
    return r, r*(c*c-1), E

print("A. one mode, w2 = lattice Laplacian + m^2")
for w2 in (0.0, 0.3, 4.0, 13.0):
    a, b, E = AB(1+w2/2)
    # (i) action on (phi, pi) in imaginary time: product of three shears = exp(generator)
    V = np.array([[1, 0], [w2/2, 1.]]); P = np.array([[1, 1.], [0, 1]])
    G = logm(V@P@V).real         # = [[0, A],[B, 0]]
    line = f"  w2={w2:5.1f}  A,B formula {a:.6f} {b:.6f}   from log of shears {G[0,1]:.6f} {G[1,0]:.6f}"
    if w2 > 0:                   # (ii) kernel of T on a grid: spectrum must be exp(-E(n+1/2)) * const
        x = np.linspace(-9, 9, 361)
        K = np.exp(-(x[:, None]-x)**2/2 - w2*(x[:, None]**2+x**2)/4)
        l = np.linalg.eigvalsh(K)[::-1]
        line += f"   E {E:.6f}, grid kernel {np.log(l[0]/l[1]):.6f} {np.log(l[1]/l[2]):.6f}"
    print(line)

def axis(f):                     # inverse transform, value along the x axis
    return np.fft.ifftn(f, axes=(0, 1, 2))[:, 0, 0]

N = 48; k = 2*np.pi*np.fft.fftfreq(N)
kx, ky, kz = np.meshgrid(k, k, k, indexing='ij')
print("\nB. scalar, 3 space dimensions. Predicted rate on axis: 2 asinh(sqrt(1+m^2/4))")
for m in (0.0, 1.0):
    w2 = 4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2)+m*m
    a, b, E = AB(1+w2/2)
    fa, fb, fe = (np.abs(axis(f)) for f in (a, b, E))
    print(f"  m={m}: predicted {2*np.arcsinh(np.sqrt(1+m*m/4)):.4f}")
    for r in (1, 2, 4, 6, 8, 10, 12):
        print(f"    r={r:2d} |A|={fa[r]:.2e} |B|={fb[r]:.2e} |E|={fe[r]:.2e}"
              f"  local rate of B {np.log(fb[r]/fb[r+1]):.3f}  r^4|E| {r**4*fe[r]:.4f}")

print("\nC. Wilson fermion r=1, 3 space dimensions. Predicted rate on axis: ln(3+m)")
sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
def hferm(kx, ky, kz, m):
    B = 1+m+3-np.cos(kx)-np.cos(ky)-np.cos(kz)
    s = np.einsum('a...,aij->...ij', np.array([np.sin(kx), np.sin(ky), np.sin(kz)]), sig)
    s2 = np.sin(kx)**2+np.sin(ky)**2+np.sin(kz)**2
    c = (1/B+B+s2/B)/2; r, _, E = AB(c)
    I = np.eye(2); t = np.zeros(kx.shape+(4, 4), complex)
    iB = (1/B)[..., None, None]
    t[..., :2, :2] = iB*I; t[..., :2, 2:] = -s*iB; t[..., 2:, :2] = -s*iB
    t[..., 2:, 2:] = (B+s2/B)[..., None, None]*I
    return (c[..., None, None]*np.eye(4)-t)*r[..., None, None], t, E
h, t, E = hferm(kx, ky, kz, 0.0)
q = (3, 7, 11); w, v = np.linalg.eigh(t[q])
print("  check h = -ln t at one k:", np.abs(-(v*np.log(w))@v.conj().T-h[q]).max(), " eigenvalues +-E:",
      np.linalg.eigvalsh(h[q]), E[q])
for m in (0.0, 0.5):
    h, t, E = hferm(kx, ky, kz, m)
    hx = np.fft.ifftn(h, axes=(0, 1, 2))[:, 0, 0]; f = np.linalg.norm(hx, axis=(1, 2), ord=2)
    fe = np.abs(axis(E))
    print(f"  m={m}: predicted {np.log(3+m):.4f}")
    for r in (1, 2, 4, 8, 12, 16):
        print(f"    r={r:2d} |h|={f[r]:.2e} local rate {np.log(f[r]/f[r+1]):.3f}   |E(x)|={fe[r]:.2e}")

print("\nD. scalar in 1+1 with diagonal links k2 (k1 = 1-2 k2): still symmetric under swapping space and time.")
print("   T > 0 needs tau(k) = k1 + 2 k2 cos k > 0 for all k, so k2 < 1/4.")
N = 4096; k = 2*np.pi*(np.arange(N)+0.5)/N    # half-shifted grid never hits k = pi
for k2 in (0.0, 0.10, 0.20, 0.24, 0.25):
    k1 = 1-2*k2; tau = k1+2*k2*np.cos(k)
    c = (2*k1+2*k2-k1*np.cos(k))/tau
    a, b, E = AB(c); b = b*tau
    xs = np.array([2, 4, 8, 16, 32, 64])
    bx = np.array([abs(np.mean(b*np.cos(k*x))) for x in xs])
    print(f"  k2={k2:.2f} |B(x)| at x={list(xs)}: "+" ".join(f"{v:.1e}" for v in bx)+f"   x|B| at 64: {64*bx[-1]:.3f}")
