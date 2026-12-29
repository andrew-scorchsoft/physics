"""D269 builder, part 4: two independent checks on locality, plus the bound proved in C-BUILD.md section 4.
 A  linked clusters on OPEN chains: h_I = H_I - H_(I less left end) - H_(I less right end) + H_(I less both).
    The infinite chain has H = sum over intervals I of h_I. Prints the operator norm of h_I against its length.
 B  the flow identity dH/ds = W(ad_H)[V], W(w) = (w/2) coth(w/2), integrated from the on-site H to H = -ln T
 C  the bound || h_S || <= 2 (4 m k/pi)^m / (1 - 2 m k/pi), m bonds, link strength k < pi/2m
"""
import numpy as np, time
t0 = time.time()
kron = lambda *a: __import__('functools').reduce(np.kron, a)

def model(K, g=0., field=0.):
    """returns q, link energy matrix (two neighbouring sites), site energy vector, time-link matrix"""
    if len(K) == 1: s = [np.array([1., -1])]
    else: s = [np.array([1, 1, -1, -1.]), np.array([1, -1, 1, -1.])]
    f = lambda: sum(k*np.outer(a, a) for k, a in zip(K, s))+(g*np.outer(s[0]*s[1], s[0]*s[1]) if len(s) == 2 else 0)
    return len(s[0]), f(), field*sum(s), np.exp(f())

def slab(n, mod, dual=False):
    """-ln T for an open chain of n sites. dual=False: V/2, B, V/2 ordering; True: B/2, V, B/2"""
    q, v, u, M = mod; V = np.zeros((q,)*n)
    for i in range(n):
        V = V+u.reshape([q if j == i else 1 for j in range(n)])
        if i < n-1: V = V+v.reshape([q if j in (i, i+1) else 1 for j in range(n)])
    V = V.ravel()
    e, z = np.linalg.eigh(M); assert e[0] > 0
    if dual: R = kron(*[(z*np.sqrt(e))@z.T]*n); T = (R*np.exp(V))@R
    else: d = np.exp(V/2); T = d[:, None]*kron(*[M]*n)*d
    w, y = np.linalg.eigh(T); return -(y*np.log(w))@y.T

def clusters(nmax, mod, dual=False):
    q = mod[0]; I = np.eye(q); H = {0: np.zeros((1, 1))}; out = []
    for n in range(1, nmax+1):
        H[n] = slab(n, mod, dual); h = H[n].copy()
        if n > 1: h -= np.kron(H[n-1], I)+np.kron(I, H[n-1])
        if n > 2: h += kron(I, H[n-2], I)
        out.append(np.linalg.norm(h, 2) if len(h) <= 1100 else max(abs(np.linalg.eigvalsh(h))))
        H.pop(n-2, None)
    return out

if __name__ == "__main__":
    Kc = .5*np.log(1+2**.5)
    print("A. operator norm of the range-n part of H, n = 1, 2, ... sites (infinite chain, exact up to round-off)")
    for tag, mod, n in (("1 species, critical, free        ", model((Kc,)), 10), ("1 species, K=Kc, field 0.1      ", model((Kc,), field=.1), 10),
                        ("1 species, K=0.7, field 0.1     ", model((.7,), field=.1), 10),
                        ("2 species K=.42,.34 g=.1        ", model((.42, .34), .1), 6), ("2 species K=.30,.20 g=.1        ", model((.3, .2), .1), 5)):
        a = clusters(n, mod); print(" ", tag, " ".join(f"{x:.1e}" for x in a), "| last ratios", " ".join(f"{a[i+1]/a[i]:.3f}" for i in range(n-4, n-1)), f"({time.time()-t0:.0f} s)", flush=True)

    print("B. flow identity on an open chain of 6 sites, K=Kc, field on the links' side 0.1, Runge-Kutta steps:")
    q, v, u, M = model((Kc,), field=.1); n = 6; V = np.zeros((2,)*n)
    for i in range(n):
        V = V+u.reshape([2 if j == i else 1 for j in range(n)])
        if i < n-1: V = V+v.reshape([2 if j in (i, i+1) else 1 for j in range(n)])
    V = np.diag(-V.ravel())
    def rhs(H):
        e, y = np.linalg.eigh(H); w = e[:, None]-e; x = np.where(abs(w) < 1e-9, 1e-9, w)
        return y@((x/2/np.tanh(x/2))*(y.T@V@y))@y.T
    e, y = np.linalg.eigh(kron(*[M]*n)); H0 = -(y*np.log(e))@y.T; Hx = slab(n, (q, v, u, M))
    for steps in (10, 20, 40):
        H = H0.copy(); d = 1/steps
        for _ in range(steps):
            a = rhs(H); b = rhs(H+d/2*a); c = rhs(H+d/2*b); H = H+d/6*(a+2*b+2*c+rhs(H+d*c))
        print(f"   {steps:3d} steps: || H_flow + ln T || = {np.linalg.norm(H-Hx, 2):.1e}")
    print("C. bound against the true norm (B/2, V, B/2 ordering), one species, m = n - 1 bonds, 40-digit arithmetic")
    import mpmath as mp; mp.mp.dps = 40
    def slab_mp(n, K):           # B/2, V, B/2 ordering in the basis where the time links are diagonal: X -> Z, ZZ -> XX
        N = 2**n; lam = [2*mp.cosh(K), 2*mp.sinh(K)]; T = mp.eye(N)
        for i in range(n-1):     # e^(K X_i X_(i+1)) = cosh K + sinh K X_i X_(i+1)
            f = 3 << i; T = mp.matrix(N, N)+mp.cosh(K)*T+mp.sinh(K)*mp.matrix([[T[r ^ f, c] for c in range(N)] for r in range(N)])
        d = [mp.sqrt(mp.fprod(lam[r >> i & 1] for i in range(n))) for r in range(N)]
        T = mp.matrix([[d[r]*T[r, c]*d[c] for c in range(N)] for r in range(N)])
        e, y = mp.eigsy(T); L = mp.diag([-mp.log(x) for x in e]); return np.array((y*L*y.T).tolist(), object)
    for K in (.02, .05, .1):
        H = {0: np.zeros((1, 1), object)}; r = []; I = np.eye(2, dtype=int).astype(object)
        for n in range(1, 6):
            H[n] = slab_mp(n, mp.mpf(K)); h = H[n]
            if n > 1: h = h-np.kron(H[n-1], I)-np.kron(I, H[n-1])
            if n > 2: h = h+np.kron(np.kron(I, H[n-2]), I)
            m = n-1
            if m: r.append(f"{np.linalg.norm(h.astype(float), 2):.1e} < {2*(4*m*K/np.pi)**m/(1-2*m*K/np.pi):.1e}")
        print(f"   K={K}: m=1..4  "+"   ".join(r), flush=True)
    print(f"time {time.time()-t0:.0f} s")
