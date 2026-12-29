"""D269 - 29 December 2026 - Claude Code agent, sign-and-fingerprint solver.
Free scalars with equal steps in every direction and a positive one-step operator.
u = 2(1-cos p0), v_i = 2(1-cos k_i).  On shell u = -4 sinh^2(E/2).

1. K = 4[1 - prod_mu cos^2(p_mu/2)]: positive, hypercubic, finite range, yet faster than light.
2. A strictly positive one-parameter family through lambda = 0.
3. The bound cosh(E/2) cos(k/2) <= 1 tested on random positive models with several fields.
"""
import itertools, numpy as np
rng = np.random.default_rng(1)

# ---------- 1 and 2: K = sum u - b e2 + c e3 - d e4, with b=t/4, c=t^2/16, d=t^3/64
# i.e. K = (4/t)[1 - prod(1 - t u_mu/4)].  t=0 standard action, t=1 the cos^2 product.
def E_family(k, t):
    v = 2*(1-np.cos(k)); B = np.prod(1-t*v/4)        # coefficient of u: must be > 0
    A = v.sum() if t == 0 else (4/t)*(1-B)
    return 2*np.arcsinh(np.sqrt(A/B)/2), B
def lam(t, n, s=0.02):
    n = np.array(n, float); n /= np.linalg.norm(n); k = s*n
    E, _ = E_family(k, t); return -(E**2-s**2)/((k**4).sum()+s**4)
print("t   lambda along (100) (110) (111) (123);  prediction 1/12 - t/8;  min coefficient of u")
for t in (0, .5, 2/3, .9, .99, .999):
    g = [E_family(np.array(q), t)[1] for q in itertools.product(np.linspace(0, np.pi, 9), repeat=3)]
    print(f"{t:.3f}", *[f"{lam(t,n):+.6f}" for n in ((1,0,0),(1,1,0),(1,1,1),(1,2,3))],
          f"{1/12-t/8:+.6f}", f"{min(g):.2e}")

# real-space check: couplings of the t-family are all ferromagnetic and lie within one step
t = .99; N = 8; p = 2*np.pi*np.arange(N)/N; w = 1-t*(2*(1-np.cos(p)))/4
P = np.einsum('i,j,k,l->ijkl', w, w, w, w); K = (4/t)*(1-P); x = np.fft.ifftn(K).real
rg = sum(abs(x[i]) > 1e-12 for i in np.ndindex(x.shape)); off = x.copy(); off[0,0,0,0] = -1
print("t=0.99: non-zero couplings", rg, "(3^4 =", 3**4, "), largest off-site entry of K", off.max())

# direct positivity check in lattice time: correlator Gram matrix, site and link reflections
def gram(Nt=256, t=.99, m2=1e-3):
    p0 = 2*np.pi*np.arange(Nt)/Nt; worst = [9, 9]
    for q in itertools.product((0, .7, 1.9, np.pi), repeat=3):
        v = 2*(1-np.cos(np.array(q))); Bk = np.prod(1-t*v/4); u = 2*(1-np.cos(p0))
        G = np.fft.ifft(1/((4/t)*(1-Bk*(1-t*u/4))+m2)).real
        n = 8
        S = np.array([[G[i+j] for j in range(n)] for i in range(n)])
        L = np.array([[G[i+j+1] for j in range(n)] for i in range(n)])
        for a, M in enumerate((S, L)): worst[a] = min(worst[a], np.linalg.eigvalsh(M)[0]/np.trace(M))
    return worst
print("smallest relative Gram eigenvalue, site / link reflection:", gram())

# ---------- 3: multi-field positive models on a square lattice (one space direction)
# K(u,v) = M0 + u A + v A' - uv C, n fields; quarter-turn exchanges A,A' via a swap matrix.
# Positive T needs A - v C > 0 for 0<=v<=4 and energies real; then test the bound.
def model(n):
    S = np.eye(2*n)[np.r_[n:2*n, 0:n]]; z = rng.choice([0, .1, 1])
    def psd(r): X = rng.normal(size=(2*n, r)); return X@X.T/(2*n)
    A = z*psd(2*n)+(1 if z < 1 else .05)*np.eye(2*n); B = S@A@S
    C = psd(2*n); C = (C+S@C@S)/2
    lo = min(np.linalg.eigvals(np.linalg.solve(C, X)).real.min() for X in (A, B)); C *= rng.choice([rng.uniform(0, 1), 1-10**rng.uniform(-6, -1)])*lo/4
    M = psd(2*n-1)*rng.choice([.03, .3, 3]); M = (M+S@M@S)/2
    M -= np.eye(2*n)*np.linalg.eigvalsh(M)[0]          # a single massless field
    return A, B, C, M
worst = slope = -9; sup = 0; tot = 0
for _ in range(6000):
    m = model(rng.integers(1, 4)); ks = np.linspace(.02, 3.1, 40)
    e = lambda k: 2*np.arcsinh(np.sqrt(np.maximum(np.sort(np.linalg.eigvals(np.linalg.solve(
        m[0]-2*(1-np.cos(k))*m[2], m[3]+2*(1-np.cos(k))*m[1])).real), 0))/2)
    E = np.array([e(k)[0] for k in ks]); c0 = e(1e-3)[0]/1e-3
    if abs(c0-1) > 1e-3: continue                   # degenerate or badly resolved massless mode
    tot += 1; worst = max(worst, np.log(np.tanh(E/4)/np.tan(ks/4)).max()); sup += (E > ks*(1+1e-9)).any()
    for k in ks[1:-1:4]:                            # slope bound, every level, massive ones too
        d = 1e-5; lo, md, hi = e(k-d), e(k), e(k+d)
        slope = max(slope, (np.abs(hi-lo)/(2*d)/(np.sinh(md/2)/np.sin(k/2))).max())
print(f"random models kept {tot}; some k with E>k in {sup}; largest ln[tanh(E/4)/tan(k/4)] = {worst:.2e} (bound: <=0)")
print(f"largest |dE/dk| sin(k/2)/sinh(E/2) over all levels = {slope:.6f} (bound: <=1)")
