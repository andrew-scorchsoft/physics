"""D269 breaker. Real time, analytic structure, locality of H=-ln T, and light cones (a=1)."""
import numpy as np
from scipy.integrate import quad
# 1. The lattice propagator is a sum over images of an ordinary (positive) propagator
E = 0.7; n = np.arange(-200000, 200001)
for p in (0.0, 0.9, 2.5):
    print("images:", 1/(2*np.cosh(E)-2*np.cos(p)), np.sum((1/(2*np.sinh(E)))*2*E/(E**2+(p+2*np.pi*n)**2)))
# same in an interacting chain: isotropic Ising in a field, L=8, ground state, operator sum s_x (zero momentum), discrete-time sum
def TM(L, Kt, Kx, h):
    s = 1-2*((np.arange(1 << L)[:, None] >> np.arange(L)) & 1)
    V = np.exp((0.5*Kx*s*np.roll(s, 1, 1)+0.5*h*s).sum(1)); return V[:, None]*np.exp(Kt*(s@s.T))*V[None, :], s
def spec(L, Kt, Kx, h):
    M, s = TM(L, Kt, Kx, h); w, v = np.linalg.eigh(M); return -np.log(w[::-1]/w[-1]), v[:, ::-1], s
e, v, s = spec(8, 0.38, 0.38, 0.05); O = s.sum(1); c = (v[:, 0]*O)@v; rho = c[1:]**2; e1 = e[1:]
t = np.arange(-400, 401); p = 0.9
G = np.array([np.sum(rho*np.exp(-e1*abs(x))) for x in t])
lhs = np.sum(G*np.cos(p*t)); m = np.arange(-20000, 20001)
rhs = sum(np.sum(rho*2*e1/(e1**2+(p+2*np.pi*k)**2)) for k in m)
print("interacting chain: lattice-time transform", lhs, " sum of images of continuous-time propagator", rhs, " all weights >=0:", rho.min() >= 0)
# 2. Where the lattice Feynman rule goes wrong: one loop at zero outside energy, energy run along the real line.
# Turning the contour leaves the edges Im z=+-pi behind; they add an absorptive part where nothing can decay.
E1 = 0.7; eps = 0.02; D = lambda z: 1/(2*np.cosh(E1)-2*np.cosh(z))
f = lambda w: -1j*np.exp(1j*eps)*D(w*np.exp(1j*eps))**2/(2*np.pi)
parts = [quad(lambda w: getattr(f(w), q), -40, 40, limit=4000, points=[-E1, E1])[0] for q in ("real", "imag")]
lat = quad(lambda q: 1/(2*np.cosh(E1)-2*np.cos(q))**2/(2*np.pi), -np.pi, np.pi)[0]
edge = quad(lambda w: 1/(2*np.cosh(E1)+2*np.cosh(w))**2/np.pi, 0, 40)[0]
print("loop: lattice sum", lat, "; along real energy", complex(*parts), "; edge term predicted", -edge)
# 3. locality of H for a free boson: E(k)^2 coefficients in 1D
N = 512; k = 2*np.pi*np.arange(N)/N
for m0 in (0.0, 0.5):
    E2 = (2*np.arcsinh(np.sqrt(np.sin(k/2)**2+m0**2/4)))**2; c = np.fft.ifft(E2).real
    r = np.arange(2, 14); a = np.abs(c[r])*r**1.5
    print(f"free boson m={m0}: decay rate per site {np.polyfit(r, -np.log(a), 1)[0]:.3f}; predicted arccosh(3+m^2/2)={np.arccosh(3+m0**2/2):.3f}")
# 4. group velocities, random momenta in 3D
rng = np.random.default_rng(0); K = rng.uniform(-np.pi, np.pi, (400000, 3)); K[:100000] *= 0.05
def vmax(Ef):
    h = 1e-5; g = [(Ef(K+h*np.eye(3)[i])-Ef(K-h*np.eye(3)[i]))/(2*h) for i in range(3)]; return np.sqrt(sum(x**2 for x in g))
def boson(m): return lambda q: 2*np.arcsinh(np.sqrt((np.sin(q/2)**2).sum(1)+m*m/4))
def wilson(m):
    def f(q):
        W = m+(1-np.cos(q)).sum(1); return np.arccosh(1+((np.sin(q)**2).sum(1)+W**2)/(2*(1+W)))
    return f
for nm, f in (("boson m=1e-3", boson(1e-3)), ("boson m=.5", boson(.5)), ("Wilson fermion r=1 m=1e-3", wilson(1e-3)), ("Wilson fermion m=.5", wilson(.5))):
    vv = vmax(f); print(f"{nm:28s} max group speed {vv.max():.6f}")
# 5. H=-ln T for the interacting chain: Pauli weight by range
def ranges(L, Kt, Kx, h):
    M, s = TM(L, Kt, Kx, h); M = M/np.trace(M); w, v = np.linalg.eigh(M); H = -(v*np.log(w))@v.T
    A = H.astype(complex).reshape((2,)*(2*L)); perm = [x for i in range(L) for x in (i, L+i)]; A = A.transpose(perm).reshape((4,)*L)
    U = 0.5*np.array([[1, 0, 0, 1], [0, 1, 1, 0], [0, 1j, -1j, 0], [1, 0, 0, -1]])
    for i in range(L): A = np.moveaxis(np.tensordot(U, A, (1, i)), 0, i)
    f = np.abs(A.ravel())**2; idx = np.indices((4,)*L).reshape(L, -1) != 0
    out = np.zeros(L+1)
    span = np.full(f.size, L)
    for st in range(L):       # shortest covering arc on the ring
        r = np.roll(idx, -st, 0); last = np.where(r.any(0), L-np.argmax(r[::-1], 0), 0); span = np.minimum(span, last)
    for d in range(L+1): out[d] = np.sqrt(f[span == d].sum()/L)
    return out
Kc = 0.5*np.log(1+np.sqrt(2))
for lab, a in (("critical", (Kc, Kc, 0)), ("in a field (not solvable), K=Kc", (Kc, Kc, .1)), ("K=.38, h=.05", (.38, .38, .05))):
    for L in (6, 8): print(f"H weight by range, {lab}, L={L}:", np.array2string(ranges(L, *a)[1:], precision=2, formatter={'float': lambda x: f'{x:.1e}'}))
