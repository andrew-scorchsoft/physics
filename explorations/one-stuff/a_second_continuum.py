"""D260, A-SECOND.md. Continuum check that four 'energy-momentum photons' close to ALL orders for ANY quadratic form.
Fields e^A_mu (16), matter scalar phi. L = det(e)[ (1/2) Z.C.Z + (1/2) K^{AB} D_A phi D_B phi - U(phi) ], Z = T^A_{BC} in frame legs.
C, K are random constant symmetric matrices: no Lorentz, rotation or parity symmetry is assumed.
G[N] = int N h + N^i(pi_A^j T^A_ij + p d_i phi) + pi_A^j d_j N^A,  N^A = N delta^A_0 + N^i e_i^A.
Claim: {G[xi],G[eta]} = s * int T^C(xi,eta) G_C. Tested off the constraint surface; fields vary along one oblique direction."""
import numpy as np
rng = np.random.default_rng(3); n = 28; m = np.array([1., 2., -1.])
k = np.fft.fftfreq(n, 1/n); k[n//2] = 0
D = np.real(np.fft.ifft(1j*k[:, None]*np.fft.fft(np.eye(n), axis=0), axis=0)); s = 2*np.pi*np.arange(n)/n
wave = lambda *sh: sum(rng.normal(size=sh+(1,))*np.cos(j*s)+rng.normal(size=sh+(1,))*np.sin(j*s) for j in (1, 2))
pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
R = rng.normal(size=(24, 24)); C = np.diag(np.where(rng.random(24) < .5, 1., -1.)) + .12*(R+R.T)
R = rng.normal(size=(4, 4)); K = np.diag([1., -1, -1, -1]) + .1*(R+R.T); a = .06
mom0 = .3*rng.normal(size=(4, 3))
x0 = np.concatenate([(np.eye(4)[:, 1:, None]+a*wave(4, 3)).ravel(), (mom0[..., None]*a+a*wave(4, 3)).ravel(), .2*wave().ravel(), .2*wave().ravel()])
def unpack(x):
    q = 12*n; return x[:q].reshape(4, 3, n), x[q:2*q].reshape(4, 3, n), x[2*q:2*q+n], x[2*q+n:]
def parts(x):
    e, pi, f, p = unpack(x); dx = lambda u: np.einsum('...t,rt->...r', u, D)
    de = dx(e); T3 = np.einsum('i,Ajt->Aijt', m, de) - np.einsum('j,Ait->Aijt', m, de); df = m[:, None]*dx(f)
    E = np.zeros((n, 4, 4), x.dtype); E[:, 0, 0] = 1; E[:, :, 1:] = np.moveaxis(e, 2, 0)          # E[t,A,mu]
    inv = np.linalg.inv(E); det = np.linalg.det(E)                                              # inv[t,mu,B]
    # torsion in frame legs is linear in the velocities V^A_j and in T3
    def frame(V, T):
        full = np.zeros((n, 4, 4, 4), x.dtype); full[:, :, 0, 1:] = V; full[:, :, 1:, 0] = -V
        full[:, :, 1:, 1:] = T; Z = np.einsum('tAmn,tmB,tnC->tABC', full, inv, inv)
        return np.stack([Z[:, A, b, c] for A in range(4) for b, c in pairs], 1)
    T = np.moveaxis(T3, 3, 0); Z0 = frame(np.zeros((n, 4, 3), x.dtype), T); zero = np.zeros_like(T)
    J = np.zeros((n, 24, 12), x.dtype)
    for A in range(4):
        for j in range(3):
            V = np.zeros((n, 4, 3), x.dtype); V[:, A, j] = 1; J[:, :, 3*A+j] = frame(V, zero)
    M = det[:, None, None]*np.einsum('tza,zy,tyb->tab', J, C, J); b = det[:, None]*np.einsum('tza,zy,ty->ta', J, C, Z0)
    P = np.moveaxis(pi, 2, 0).reshape(n, 12); V = np.linalg.solve(M, (P-b)[..., None])[..., 0]
    h = .5*np.einsum('ta,ta->t', P-b, V) - .5*det*np.einsum('tz,zy,ty->t', Z0, C, Z0)
    d0 = inv[:, 0]; ds = np.einsum('tiA,it->tA', inv[:, 1:], df)                                   # D_A phi = inv^mu_A d_mu phi
    mm = det*np.einsum('tA,AB,tB->t', d0, K, d0); bb = det*np.einsum('tA,AB,tB->t', d0, K, ds); w = (p-bb)/mm
    h = h + .5*(p-bb)*w - .5*det*np.einsum('tA,AB,tB->t', ds, K, ds) + det*(.7*f**2+.3*f**4)
    e3 = np.moveaxis(e[1:], 2, 0); return e, pi, p, df, T3, np.moveaxis(V.reshape(n, 4, 3), 0, 2), h, np.linalg.inv(e3), dx
def split(N, e, i3):
    Ni = np.einsum('tia,at->it', i3, N[1:]); return N[0]-np.einsum('it,it->t', Ni, e[0]), Ni
def G(x, N):
    e, pi, p, df, T3, V, h, i3, dx = parts(x); N0, Ni = split(N, e, i3)
    return np.sum(N0*h + np.einsum('it,Ajt,Aijt->t', Ni, pi, T3) + p*np.einsum('it,it->t', Ni, df) + np.einsum('Ajt,j,At->t', pi, m, dx(N)))
def grad(N):
    g = np.zeros(len(x0))
    for i in range(len(x0)):
        y = x0.astype(complex); y[i] += 1e-30j; g[i] = G(y, N).imag/1e-30
    return g
q = 12*n
for trial in range(2):
    xi, eta = .5*wave(4), .5*wave(4); g1, g2 = grad(xi), grad(eta)
    pb = g1[:q]@g2[q:2*q]-g1[q:2*q]@g2[:q] + g1[2*q:2*q+n]@g2[2*q+n:]-g1[2*q+n:]@g2[2*q:2*q+n]
    e, pi, p, df, T3, V, h, i3, dx = parts(x0); a0, ai = split(xi, e, i3); b0, bi = split(eta, e, i3)
    Tx = np.einsum('it,jt,Cijt->Ct', ai, bi, T3) + np.einsum('jt,Cjt->Ct', a0*bi-b0*ai, V)
    print(f'smearing {trial}: bracket {pb:+.9f}   int T(xi,eta).G {G(x0, Tx):+.9f}')
    assert abs(abs(pb)-abs(G(x0, Tx))) < 1e-5*abs(pb)
