"""Sign of the 'phantom dust' that noise leaves behind, for noise in each part of the metric.

Setting (as in 2407.13820): noise is added to the momentum equation of general relativity,
matter is conserved, and we follow what an observer would call missing dust,
C a^3 with C = 3H^2/(8 pi G) - rho - rho_waves. Ito noise. Units 8 pi G = 1.

1. Algebra: the drift of the Hamiltonian constraint is the supermetric contracted with
   the noise covariance. Traceless parts and the trace enter with opposite signs.
2. Simulation: a homogeneous but unequal expansion (Bianchi I) with dust, which holds the
   zero-momentum versions of both the tensor modes and the trace. It uses the full
   non-linear ij equations and knows nothing about step 1."""
import numpy as np
import sympy as sp


def algebra():
    """Drift for unit noise in the traceless part (5 components) and in the trace (1)."""
    d = lambda i, j: 1 if i == j else 0
    R = range(3); q = sp.Rational
    G = lambda i, j, k, l: q(1, 2)*(d(i,k)*d(j,l) + d(i,l)*d(j,k) - d(i,j)*d(k,l))
    I = lambda i, j, k, l: q(1, 2)*(d(i,k)*d(j,l) + d(i,l)*d(j,k))
    T = lambda i, j, k, l: q(1, 3)*d(i,j)*d(k,l)
    s = lambda K: sum(G(i,j,k,l)*K(i,j,k,l) for i in R for j in R for k in R for l in R)
    tr = s(T); less = s(lambda *x: I(*x) - T(*x))
    a, b = sp.symbols("alpha beta", positive=True)
    dT, dS = 1/a, (a - b)/(a*(a - 4*b))       # spatial block of the inverse of alpha I - beta g g
    thr = sp.solve(sp.together(less*dT + tr*dS), b)[0]/a
    # check the inverse itself with explicit 4D matrices at one numerical point
    eta = np.diag([-1., 1, 1, 1]); A, B = 1.0, 0.1
    idx = [(m, n) for m in range(4) for n in range(4)]
    I4 = np.array([[.5*(eta[m,r]*eta[n,s_]+eta[m,s_]*eta[n,r]) for r, s_ in idx] for m, n in idx])
    g = np.array([eta[m, n] for m, n in idx]); J = np.kron(eta, eta)
    M = A*I4 - B*np.outer(g, g)
    Inv = (I4 + B/(A - 4*B)*np.outer(g, g))/A
    ok = np.allclose(M @ J @ Inv, I4)
    return less, tr, thr, ok


def conserved():
    """The same sum for the conserved kernel of 2605.05375, (P2 + P0s/(1-3 beta/alpha))/alpha,
    for a wave of frequency w and wavenumber k. With theta_ij = diag(A,1,1), A = w^2/(w^2-k^2).
    Returns the spin-2 and spin-0 sums as functions of A, the threshold at A = 1 (uniform noise,
    or the part that is white in time at any k), and the noise power in the vector part."""
    A, a, b = sp.symbols("A alpha beta"); q = sp.Rational
    th = sp.diag(A, 1, 1); R = range(3)
    s = lambda K: sp.expand(sum((q(1, 2)*((i==k)*(j==l) + (i==l)*(j==k) - (i==j)*(k==l)))*K(i,j,k,l)
                                for i in R for j in R for k in R for l in R))
    P0 = lambda i, j, k, l: th[i,j]*th[k,l]/3
    P2 = lambda i, j, k, l: (th[i,k]*th[j,l] + th[i,l]*th[j,k])/2 - P0(i,j,k,l)
    s2, s0 = s(P2), s(P0)
    thr = sp.solve(sp.together(s2.subs(A, 1)/a + s0.subs(A, 1)/(a - 3*b)), b)[0]/a
    vector = 2*P2(0, 1, 0, 1)                    # unit tensor (e1 e2 + e2 e1)/sqrt 2
    # the two transverse-traceless waves: e = (e22 - e33)/sqrt 2 and (e23 + e32)/sqrt 2
    tt = (P2(1,1,1,1) + P2(2,2,2,2) - 2*P2(1,1,2,2))/2, 2*P2(1,2,1,2)
    return s2, s0, thr, sp.simplify(vector), [sp.simplify(t) for t in tt]


def simulate(kind, n=200000, sig=0.02, seed=0, T=1.0, dt=2e-3, noise=True):
    """Expansion rates H1..H3, dust rho. -(Hj' + Hk' + Hj^2 + Hk^2 + Hj Hk) = xi_i."""
    rng = np.random.default_rng(seed)
    H = np.full((n, 3), 2/3.); lna = np.zeros(n)            # t0 = 1, matter era
    rho0 = 3*(2/3.)**2; dW_tot = 0
    w1 = np.array([1, -1, 0])/np.sqrt(2); w2 = np.array([1, 1, -2])/np.sqrt(6); w0 = np.ones(3)/np.sqrt(3)
    vecs = [w1, w2] if kind == "traceless" else [w0]
    def drift(H):
        S = -np.stack([H[:,j]**2 + H[:,k]**2 + H[:,j]*H[:,k] for j, k in ((1,2),(2,0),(0,1))], 1)
        return S.sum(1, keepdims=True)/2 - S                 # solve Hj'+Hk' = S_i
    for _ in range(int(T/dt)):
        v = np.exp(-1.5*lna)[:, None]                        # invariant delta function: a^-3/2
        kick = 0
        if noise:
            xi = sum(rng.standard_normal((n//2, 1))*u for u in vecs)*sig*np.sqrt(dt)
            xi = np.vstack([xi, -xi])*v                      # mirror pairs cancel the linear term
            S = -xi; kick = S.sum(1, keepdims=True)/2 - S
        k1 = drift(H); k2 = drift(H + dt*k1 + kick)
        lna = lna + dt*(H.sum(1) + .5*dt*k1.sum(1) + .5*np.sum(kick, 1) if noise else H.sum(1)+.5*dt*k1.sum(1))/3
        H = H + .5*dt*(k1 + k2) + kick
    a3 = np.exp(3*lna)
    C = (H[:,0]*H[:,1] + H[:,1]*H[:,2] + H[:,2]*H[:,0])*a3 - rho0
    m = .5*(C[:n//2] + C[n//2:])
    # step 1's prediction: d(C a^3)/dt = -(1/2) * (sum over noise components of G:K) * sig^2 * 2
    return m.mean(), m.std()/np.sqrt(n//2)


if __name__ == "__main__":
    print("traceless, trace, threshold beta/alpha, inverse ok:", algebra())
    print("conserved kernel: spin 2, spin 0, threshold, vector power, wave power:", conserved())
    print("no noise      ", simulate("trace", n=200, noise=False))
    for k in ("traceless", "trace"): print(k, simulate(k))
