"""D269 builder, part 3: one-loop speed difference, real scalar + Dirac fermion with coupling g phi psibar psi, 3+1 dimensions.
Wilson fermion with r = 1 in the time direction and nearest-neighbour scalar, so T is positive (while |g phi| < bare mass).
Space step 1, time step 1/xi. xi = 1: equal steps. xi = 2, 4: unequal, both species tuned to speed 1 at tree level.
Physical pole masses are held at M for both species. Output: one-loop shift of c^2 = M E''(0), per g^2.
Check: at zero momentum the p_x^2 and p_4^2 coefficients of the scalar self-energy again, from position space by FFT.
"""
import numpy as np, sys, time
from scipy.optimize import brentq
t0 = time.time()

def props(kx, ky, kz, q, m, xi):
    s = [np.sin(kx), np.sin(ky), np.sin(kz), xi*np.sin(q)]
    W = m+3-np.cos(kx)-np.cos(ky)-np.cos(kz)+xi*(1-np.cos(q))
    return s, W, s[0]**2+s[1]**2+s[2]**2+s[3]**2+W*W
def D0(kx, ky, kz, q, m2, xi):
    return 4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2)+4*xi*xi*np.sin(q/2)**2+m2

def loops(ps, m, m2, xi, N):
    """Pi, A_x, A_4, C at each external (p_x, p_4) in ps (p_4 per time step, may be imaginary), g = 1"""
    return (half(ps, m, m2, xi, N, 0.)+half(ps, m, m2, xi, N, .5))/2

def half(ps, m, m2, xi, N, sh):
    """grid shifted by sh; the average over sh = 0, 1/2 removes the leading finite-size error, of order exp(-M N/2)"""
    k = 2*np.pi*(np.arange(N)+sh)/N; N4 = int(xi*N); q = 2*np.pi*(np.arange(N4)+sh)/N4
    r = k[k <= np.pi+1e-9]; one = np.where((r < 1e-9) | (abs(r-np.pi) < 1e-9), 1., 2.)
    iy, iz = np.triu_indices(len(r)); wt = np.where(iy == iz, 1, 2)*one[iy]*one[iz]; ky = r[iy]; kz = r[iz]
    ky, kz = ky[:, None], kz[:, None]; w = wt[:, None]/N**3*xi/N4
    out = np.zeros((len(ps), 4), complex)
    for kx in k:
        for i, (px, p4) in enumerate(ps):
            s, W, n = props(kx+px/2, ky, kz, q+p4/2, m, xi); s2, W2, n2 = props(kx-px/2, ky, kz, q-p4/2, m, xi)
            out[i, 0] += np.sum(w*4*(W*W2-s[0]*s2[0]-s[1]*s2[1]-s[2]*s2[2]-s[3]*s2[3])/(n*n2))
            y = w/n/D0(kx-px/2, ky, kz, q-p4/2, m2, xi)
            out[i, 1] += np.sum(y*s[0]); out[i, 2] += np.sum(y*s[3]); out[i, 3] -= np.sum(y*W)
    return out

def shift(M, xi, N):
    # tree level: scalar D(p, iE) = 4 sin^2(p/2) - 4 xi^2 sinh^2(E/2xi) + m2 ; fermion F(p, iE) = sin^2 p - xi^2 sinh^2 + W^2
    m2 = 4*xi**2*np.sinh(M/2/xi)**2; m = xi*(np.exp(M/xi)-1)      # W0 = xi sinh at the pole
    F = lambda p, E, m: np.sin(p)**2-xi**2*np.sinh(E/xi)**2+(m+1-np.cos(p)+xi*(1-np.cosh(E/xi)))**2
    assert abs(F(0, M, m)) < 1e-12
    h = .05*M; ps = [(0, 1j*M/xi), (h, 1j*M/xi), (0, 1j*(M+h)/xi), (0, 1j*(M-h)/xi)]
    L = loops(ps, m, m2, xi, N); assert abs(L[:, [0, 1, 3]].imag).max() < 1e-9
    # scalar
    Dkk = 2.; DE = -2*xi*np.sinh(M/xi); Pi = L[:, 0].real
    Pkk = 2*(Pi[1]-Pi[0])/h**2; PE = (Pi[2]-Pi[3])/2/h
    c0s = -M*Dkk/DE; dcs = -M*(Pkk/DE-Dkk*PE/DE**2)
    # fermion: first-order change of F = 2 s.A + 2 W C, plus the bare-mass shift that keeps the pole at M
    def dF(i):
        p, p4 = ps[i]; s4 = xi*np.sin(p4); W = m+1-np.cos(p)+xi*(1-np.cos(p4))
        return (2*np.sin(p)*L[i, 1]+2*s4*L[i, 2]+2*W*L[i, 3]).real
    d = [dF(i) for i in range(4)]; e = 1e-3
    Fkk = lambda m: 2*(1+m+xi*(1-np.cosh(M/xi)))
    FE = lambda m: -2*xi*np.sinh(M/xi)*np.cosh(M/xi)-2*(m+xi*(1-np.cosh(M/xi)))*np.sinh(M/xi)
    Fm = 2*(m+xi*(1-np.cosh(M/xi))); dm = -d[0]/Fm
    dkk = 2*(d[1]-d[0])/h**2+2*dm; dE = (d[2]-d[3])/2/h-2*np.sinh(M/xi)*dm
    c0f = -M*Fkk(m)/FE(m); dcf = -M*(dkk/FE(m)-Fkk(m)*dE/FE(m)**2)
    return c0s, c0f, dcs, dcf

def check(xi, m=.5, m2=.25, N=36):
    """second derivatives at p = 0 (per physical momentum), by position-space moments and by the momentum sum"""
    k = 2*np.pi*(np.arange(N)+.5)/N; N4 = int(xi*N); q = 2*np.pi*(np.arange(N4)+.5)/N4
    K = np.meshgrid(k, k, k, q, indexing='ij', sparse=True); s, W, n = props(*K, m, xi)
    x = np.fft.fftfreq(N, 1/N); t = np.fft.fftfreq(N4, 1/N4); X = x[:, None, None, None]
    ph = lambda f: np.fft.ifftn(f)*np.exp(1j*np.pi*(X+x[:, None, None]+x[:, None])/N)*np.exp(1j*np.pi*t/N4)*xi
    G = [ph(f/n) for f in s]; w = ph(W/n); d = ph(1/D0(*K, m2, xi)*np.ones(n.shape))
    P = 4/xi*(np.abs(w)**2-sum(np.abs(g)**2 for g in G))
    pos = [-np.sum(P*X**2), -np.sum(P*(t/xi)**2), np.sum(-1j*X*G[0]*d).real/xi, np.sum(-1j*t/xi*G[3]*d).real/xi]
    h = .02; L = half([(0, 0), (h, 0), (0, h/xi)], m, m2, xi, N, .5).real
    mom = [2*(L[1, 0]-L[0, 0])/h**2, 2*(L[2, 0]-L[0, 0])/h**2, L[1, 1]/h, L[2, 2]/h]
    return pos, mom

if __name__ == "__main__":
    print("check at p = 0: scalar d2Pi/dpx2, d2Pi/dp4^2; fermion dA_x/dpx, dA_4/dp4")
    for xi in (1, 2):
        for n, r in zip(("position-space FFT", "momentum sum      "), check(xi)): print(f"  xi={xi} {n} "+" ".join(f"{v:+.6f}" for v in r))
    print("one-loop shifts per g^2. leak = (c2_scalar - c2_fermion) at order g^2")
    for xi, Ms in ((1, (.6, .4, .3, .2, .15, .1)), (2, (.4, .3, .2)), (4, (.4, .3))):
        for M in Ms:
            N = int(np.ceil(14/M/2))*2
            a, b, c, d = shift(M, xi, N)
            print(f" xi={xi} M={M:.2f} N={N:3d} tree c2 {a:.5f} {b:.5f}  shift scalar {c:+.6f} fermion {d:+.6f}  leak {c-d:+.6f}  leak/M^2 {(c-d)/M**2:+.5f}  ({time.time()-t0:.0f} s)", flush=True)
