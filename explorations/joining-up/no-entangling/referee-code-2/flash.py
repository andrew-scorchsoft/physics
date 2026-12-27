"""Second referee, part B: the flash counterexample, a stronger one, and the inequality. Own code."""
import numpy as np, cvxpy as cp
from scipy.linalg import expm
rng = np.random.default_rng(7); dag = lambda z: z.conj().T
def low(z): return np.linalg.eigvalsh((z + dag(z))/2)[0]
def pairmodes(N):
    a1 = np.diag(np.sqrt(np.arange(1., N)), 1); return np.kron(a1, np.eye(N)), np.kron(np.eye(N), a1)
def tmsv(N, x, u):                                           # two-mode squeezed vacuum with <ab> = x e^{iu}
    s = .5*np.arcsinh(2*x); v = np.zeros(N*N, complex); v[np.arange(N)*(N + 1)] = (np.tanh(s)*np.exp(1j*u))**np.arange(N)/np.cosh(s); return v

print("1. The flash as given. Full state of species 1 and the helper, species 2 traced out, and also kept")
N, m, R = 12, 3, .1; a, b = pairmodes(N); X = a@b; na = dag(a)@a; e0 = np.array([1, 0.])
for d in (1., .5, .25):
    J = [(np.outer(e0, np.array([d, np.exp(2j*np.pi*j/m)]).conj())/np.sqrt(m), tmsv(N, R/d, 2*np.pi*j/m)) for j in range(m)]
    J.append((np.sqrt(1 - d*d)*np.outer(e0, e0), tmsv(N, 0, 0)))
    tp = sum(dag(k)@k for k, _ in J)
    # input: species 2 maximally entangled with a two-level helper. Output on (1, 2, helper)
    rho = 0
    for k, s in J:
        psi = np.kron(s, (k@np.eye(2)).reshape(-1)/np.sqrt(2)); rho = rho + np.outer(psi, psi.conj())
    D = N*N; T = rho.reshape(D, 4, D, 4).transpose(0, 3, 2, 1).reshape(4*D, 4*D)            # 1 | 2+helper
    U = rho.reshape(D, 2, 2, D, 2, 2).transpose(0, 1, 5, 3, 4, 2).reshape(4*D, 4*D)         # 1+2 | helper
    Es = lambda O: sum(dag(k)@k*(s.conj()@O@s) for k, s in J)
    n = (np.sqrt(1 + 4*(R/d)**2) - 1)/2
    print(f"   d={d}: trace kept {abs(tp - np.eye(2)).max():.0e}; least PT eigenvalue 1|2h {low(T):+.0e}, 12|h {low(U):+.0e}; response {abs(Es(X)[0,1]):.5f} (rest {abs(Es(X) - np.diag([Es(X)[0,1]], 1)).max():.0e}); made {Es(na)[0,0].real:.6f} = d^2 n {d*d*n:.6f}; heat {Es(na)[1,1].real:.4f} = n {n:.4f}; (2): {R*R:.6f} = {d*d*n*(1 + n):.6f}")

print("2. A stronger one [mine]: the average law is exactly c x (ab of species 2) as an operator, on every input state")
# flash vectors d|00> + sqrt(1/2) e^{iu}|11>, plus half of a coherent-state measurement |A,B> with the vacuum cut out
M = 5; a2, b2 = pairmodes(M); c = .1
P0 = np.eye(M*M); P0[0, 0] = 0; keep = [i*M + j for i in range(M - 1) for j in range(M - 1)]
gl, wl = np.polynomial.laguerre.laggauss(24); K = 12; ph = np.exp(2j*np.pi*np.arange(K)/K)
from math import factorial
coh = np.zeros((M, 24, K), complex)
for k in range(M): coh[k] = (gl**(k/2)/np.sqrt(factorial(k)))[:, None]*ph[None]**k
one = np.zeros((M, M, 2), complex)
for f in range(2):                                            # integral of A^f |A><A| over the plane
    one[:, :, f] = np.einsum('irk,jrk,r,rk->ij', coh, coh.conj(), wl, (np.sqrt(gl)[:, None]*ph)**f)/K
half = lambda f: .5*P0@np.kron(one[:, :, f], one[:, :, f])@P0
for d in (.7, .1, .01):
    pov = half(0) + 0j; law = 2*c*half(1)
    for j in range(5):
        u = np.exp(2j*np.pi*j/5); v = np.zeros(M*M, complex); v[0] = d; v[M + 1] = u*np.sqrt(.5)
        pov += np.outer(v, v.conj())/5; law += np.outer(v, v.conj())/5*(np.sqrt(2)*c/d)*u
    x = np.sqrt(2)*c/d; n = (np.sqrt(1 + 4*x*x) - 1)/2
    err = abs(law - c*a2@b2)[np.ix_(keep, keep)].max()
    print(f"   d={d}: size of law {abs(law).max():.3f}, law minus c ab: {err:.0e}; 1 - (sum of tests) has least eigenvalue {low((np.eye(M*M) - pov)[np.ix_(keep, keep)]):+.3f} >= 0; made from the vacuum {d*d*n:.2e}, <X+X> {d*d*n*(2*n + 1):.2e}")

print("3. In Fock space [mine]: J = d P + e^{-iu}|00><11|, P = 1 - |11><11|, rest sqrt(1-d^2) P. Species 2's own channel")
M = 4; a2, b2 = pairmodes(M); v00 = np.eye(M*M)[0]; v11 = np.eye(M*M)[M + 1]; P = np.eye(M*M) - np.outer(v11, v11)
chans = []
for d in (.9, .3, .01):
    Ks = [(d*P + np.exp(-2j*np.pi*j/3)*np.outer(v00, v11))/np.sqrt(3) for j in range(3)] + [np.sqrt(1 - d*d)*P]
    C = sum(np.outer(k.reshape(-1), k.reshape(-1).conj()) for k in Ks); chans.append(C)
    tp = abs(sum(dag(k)@k for k in Ks) - np.eye(M*M)).max()
    resp = sum(dag(k)@k*(R/d)*np.exp(2j*np.pi*j/3) for j, k in enumerate(Ks[:3]))
    print(f"   d={d}: trace kept to {tp:.0e}; response minus R|00><11| {abs(resp - R*np.outer(v00, v11)).max():.0e}; species 2's whole channel differs from d=0.9 by {abs(C - chans[0]).max():.0e}")
print("   Boost integral of d^2 n and d^2 n gamma over velocities, R = 0.1, d = 1/(2 gamma^5), top rapidity 5, 10, 15, 20:")
eta = np.linspace(0, 20, 400001); g = np.cosh(eta); d = .5/g**5; x = R/d; n = 2*x*x/(np.sqrt(1 + 4*x*x) + 1)
for w, nm in ((1, "number"), (g, "energy")):
    y = np.cumsum(4*np.pi*np.sinh(eta)**2*d*d*n*w)*(eta[1]); print("     ", nm, [round(float(y[i]), 6) for i in (100000, 200000, 300000, 400000)])

print("4. Inequality (2) on random joint product kicks; and with the excess heat only [mine]")
def norm(Ks): w, V = np.linalg.eigh(sum(dag(k)@k for k in Ks)); r = V@np.diag(w**-.5)@dag(V); return [k@r for k in Ks]
g_ = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
af = np.kron([[0, 1], [0, 0]], np.eye(2)); bf = np.kron(np.diag([1., -1]), [[0, 1], [0, 0]])
N = 9; ab_, bb_ = pairmodes(N)
for nm, A, B, boson in (("bosons", ab_, bb_, 1), ("fermions", af, bf, 0)):
    lo = lo2 = 9
    for _ in range(3000):
        Ms = norm([g_(1, 2)*np.array([10**rng.uniform(-2, .5), 1]) for _ in range(3)] + [np.eye(2)*rng.uniform(0, 1)])
        S = []
        for _k in Ms:
            v = g_(A.shape[0])*np.exp(-rng.uniform(0, 3)*np.arange(A.shape[0])/A.shape[0]) if not boson else tmsv(N, rng.uniform(0, .8), rng.uniform(0, 7)) + .1*g_(N*N)*np.kron(.4**np.arange(N), .4**np.arange(N))
            v[0] += rng.uniform(0, 3); S.append(v/np.linalg.norm(v))
        E = lambda O: sum(dag(k)@k*(s.conj()@O@s) for k, s in zip(Ms, S))
        r = abs(E(A@B)[0, 1]); nA, nB = E(dag(A)@A).real, E(dag(B)@B).real
        lo = min(lo, nA[0, 0]*(1 + boson*nB[1, 1])/r**2)
        if boson:
            h = max(0, nB[1, 1] - nB[0, 0]); mu = (np.sqrt((1 + h)**2 + 4*r*r) - 1 - h)/2; lo2 = min(lo2, max(nA[0, 0], nB[0, 0])/mu)
    if boson:
        for d in (1., .1, .01):
            x = .1/d; n = (np.sqrt(1 + 4*x*x) - 1)/2; h = n*(1 - d*d); print(f"   flash d={d}: glow/mu with the excess heat = {d*d*n*2/(np.sqrt((1 + h)**2 + .04) - 1 - h):.6f}")
    print(f"   {nm}: least nu(S+H)/|r|^2 = {lo:.4f}" + (f"; least max(nu, nu')/mu = {lo2:.4f}" if boson else ""))

print("5. Least glow over every non-entangling channel, two levels each (own programme)")
for r in (.1, .3, .45):
    C = cp.Variable((4, 4), hermitian=True)                   # Choi: input 2 (index i) x output 1 (index o), entry [2i+o, 2j+p] = <o|E(|i><j|)|p>
    pt = cp.bmat([[C[2*j + o, 2*i + p] for j in (0, 1) for p in (0, 1)] for i in (0, 1) for o in (0, 1)])
    cons = [C >> 0, pt >> 0] + [C[2*i, 2*j] + C[2*i + 1, 2*j + 1] == (i == j) for i in (0, 1) for j in (0, 1)]
    cons += [C[2*1 + 1, 2*0 + 0] == r]                        # <1|E(|1><0|)|0> : X = |0><1| read on |chi><0|
    pr = cp.Problem(cp.Minimize(cp.real(C[1, 1])), cons); pr.solve(solver='CLARABEL')
    print(f"   r = {r}: {pr.value:.6f}   (1 - sqrt(1 - 4r^2))/2 = {(1 - np.sqrt(1 - 4*r*r))/2:.6f}")
