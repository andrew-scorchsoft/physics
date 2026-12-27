"""Random and hostile tests of the three inequalities in PROOF.md sections 2 and 4. Kicks are products k_j (species 2) x U_j (species 1).
Everything is computed from full matrices, not from the formulas in the proof."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(5); dag = lambda z: z.conj().T
N = 7; a1 = np.diag(np.sqrt(np.arange(1., N)), 1); a, b = np.kron(a1, np.eye(N)), np.kron(np.eye(N), a1)
X = a@b; num = dag(a)@a + dag(b)@b; e = np.zeros(N*N); e[N + 1] = 1; pair = np.zeros((N*N, N*N)); pair[0, N + 1] = 1
def tmsv(x, u):
    s = .5*np.arcsinh(2*x); v = np.zeros(N*N, complex); v[np.arange(N)*(N + 1)] = (np.tanh(s)*np.exp(1j*u))**np.arange(N); return v/np.linalg.norm(v)
def quantities(ks, vs, chi, Xop=X):
    """ks: matrices on species 2 with vacuum = e_0; vs: unit vectors U_j|0>; L*(Y) between vacuum 1 states."""
    D = ks[0].shape[0]; o = np.eye(D)[0]; G = lambda Y: sum(dag(k)@k*(v.conj()@Y@v) for k, v in zip(ks, vs))
    c = [k[0, 0] for k in ks]; GX, Gn, Ge = G(Xop), G(num), G(np.outer(e, e))
    return dict(y=abs(o@GX@chi), y1=abs(o@G(pair)@chi), nu=Gn[0, 0].real, H=(chi.conj()@Gn@chi).real, pi=Ge[0, 0].real,
        Gam=sum(np.linalg.norm((k - ci*np.eye(D))@chi)**2 for k, ci in zip(ks, c)), g=sum(abs(chi.conj()@k@o)**2 for k in ks),
        gtot=sum(np.linalg.norm(k@o - ci*o)**2 for k, ci in zip(ks, c)))
def A(q): return q['y']/(2*np.sqrt(q['nu']*(2*q['H'] + 2*q['nu'] + q['Gam'])) + q['nu']/2 + np.sqrt(q['nu']*q['g']))
def B(q): return q['y1']/(2*np.sqrt(q['pi']*q['Gam']) + np.sqrt(q['pi']*q['g']))
def F2(ks, vs, q):                                      # right side of (8), S = 1
    n = [(v.conj()@num@v).real for v in vs]; f = sum(np.linalg.norm(k[:, 0])**2*x*(x + 1) for k, x in zip(ks, n)); return q['y']/((2*np.sqrt(q['Gam']) + np.sqrt(q['g']))*np.sqrt(f))
def unpack(z, J, D):
    i = 0; ks, vs = [], []
    for _ in range(J):
        m = z[i:i + 2*D*D].reshape(2, D, D); i += 2*D*D; ks.append(m[0] + 1j*m[1])
        s, u, w = z[i:i + 3]; i += 3; v = tmsv(np.exp(np.clip(s, -9, .3)), u); v = v + w*np.eye(N*N)[0]; vs.append(v/np.linalg.norm(v))
    return ks, vs
chi = np.eye(3)[1]
hi = [0, 0]
for _ in range(4000):
    J = rng.integers(1, 5); z = rng.normal(size=J*(18 + 3)); z *= 10**rng.uniform(-2, 1, size=z.size); q = quantities(*unpack(z, J, 3), chi); hi = [max(hi[0], A(q)), max(hi[1], B(q))]
print("1. (A) heat-and-damage bound and (B) one-pair bound: left/right, must be <= 1")
print("   largest over 4000 random kick sets:", np.round(hi, 4))
for f, nm in ((A, "A"), (B, "B")):
    best = 0
    for t in range(6):
        J = 2; r = minimize(lambda z: -f(quantities(*unpack(z, J, 3), chi)), rng.normal(size=J*21), method='Powell', options=dict(maxiter=12, maxfev=12000)); best = max(best, -r.fun)
    print(f"   hostile search on ({nm}): {best:.4f}")
top = 0
for _ in range(4000):
    J = rng.integers(1, 5); z = rng.normal(size=J*21)*10**rng.uniform(-2, 1, size=J*21); ks, vs = unpack(z, J, 3); top = max(top, F2(ks, vs, quantities(ks, vs, chi)))
r = [minimize(lambda z: -F2(*unpack(z, 1, 3), quantities(*unpack(z, 1, 3), chi)), rng.normal(size=21), method='Powell', options=dict(maxiter=12, maxfev=8000)).fun for _ in range(5)]
print(f"   (8), the mean-square bound: {top:.4f} over 4000 random sets; hostile search {-min(r):.4f}")
print("2. The rare flash of joint-kicks: pull fixed at 0.1, vacuum glow -> 0, and what pays for it")
def flash(d, R=.1, m=3): 
    return [np.array([[d, np.exp(-2j*np.pi*j/m)], [0, 0]])/np.sqrt(m) for j in range(m)], [2*np.pi*j/m for j in range(m)]
N0 = N
for d in (1., .5, .25): 
    ks, us = flash(d); N = 26; a1 = np.diag(np.sqrt(np.arange(1., N)), 1); aa, bb = np.kron(a1, np.eye(N)), np.kron(np.eye(N), a1)
    vs = [tmsv(.1/d, u) for u in us]; X_, num_ = aa@bb, dag(aa)@aa + dag(bb)@bb; G = lambda Y: sum(dag(k)@k*(v.conj()@Y@v) for k, v in zip(ks, vs))
    p1 = np.zeros((N*N, N*N)); p1[0, N + 1] = 1; Gn = G(num_)
    print(f"   d={d:<5}: <ab> pull {abs(G(X_)[0,1]):.4f}; one-pair pull {abs(G(p1)[0,1]):.4f}; vacuum glow {Gn[0,0].real:.4f}; heat with matter {Gn[1,1].real:.4f}")
N = N0
print("3. (C) local bound: species 2 is left x right with an entangled vacuum; kicks on the left, chi' on the right")
hi = 0
for _ in range(3000):
    D = 3; lam = rng.dirichlet(np.ones(D)*rng.uniform(.2, 3)); om = np.diag(np.sqrt(lam))          # vacuum as a matrix, <A x B> = Tr(om+ A om B^T)
    J = rng.integers(1, 5); z = rng.normal(size=J*21)*10**rng.uniform(-2, 1, size=J*21); ks, vs = unpack(z, J, D)
    cp = rng.normal(size=(D, D)) + 1j*rng.normal(size=(D, D)); cp -= np.trace(om@om@cp.T)*np.eye(D); sup = np.linalg.norm(cp, 2)
    y = nu = g = 0
    for k, v in zip(ks, vs):
        ko = k@om; y += np.trace(dag(ko)@ko@cp.T)*(v.conj()@X@v); n = (v.conj()@num@v).real; nu += np.linalg.norm(ko)**2*n
        c = np.trace(dag(om)@ko); g += np.linalg.norm(ko - c*om)**2
    hi = max(hi, abs(y)/(sup*(2*nu + 3*np.sqrt(g*nu))))
print(f"   largest left/right over 3000 random cases: {hi:.4f}  (must be <= 1)")
