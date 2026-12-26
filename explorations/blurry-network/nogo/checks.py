"""Checks for PROOF.md. Run: python checks.py (about a minute, one core).
Tries to break each bound with explicit examples; none of this is a proof."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.optimize import brentq
rng = np.random.default_rng(1)

print("N2. Three pairwise exclusive questions (E_i+E_j<=1, W(E_i)>=1/2-e)")
# best found spread |(E1-1/2)Omega| against the bound (3/2)sqrt(2e)
for e in (1e-1, 1e-2, 1e-3):
    best = 0
    for q in np.linspace(.01, .5, 50):          # E2=E3=1/2-Q, E1=1/2+Q, Q=q|v><v|
        s = min(1, e/q); best = max(best, q*np.sqrt(s))
    # random search: X2=-A, X3=-B, X1<=min(A,B), rejecting those that break a condition
    for _ in range(20000):
        d = 3; M = [rng.normal(size=(d, d)) for _ in range(3)]
        X = [(m+m.T)/2*rng.uniform(0, .5) for m in M]
        # shift to satisfy the pairwise conditions
        t = max(np.linalg.eigvalsh(X[i]+X[j])[-1] for i, j in ((0,1),(0,2),(1,2)))
        X = [x-np.eye(d)*max(t, 0)/2 for x in X]
        c = max(max(abs(np.linalg.eigvalsh(x))) for x in X)
        X = [x*min(1, .5/c) for x in X]
        w, v = np.linalg.eigh(sum(X)); o = v[:, -1]
        m = min(o@x@o for x in X)
        if m < -e: X = [x*e/(-m) for x in X]
        best = max(best, max(np.linalg.norm(x@o) for x in X))
    print(f"  e={e:g}: largest spread found {best:.4f}, bound {1.5*np.sqrt(2*e):.4f}")

print("N3. Sharp questions, n observers: overlap needed, and yes-yes chance")
for n in (3, 4, 10, 100):
    dl = (n-2)/(2*(n-1)); G = np.full((n, n), dl)+np.eye(n)*(1-dl)
    L = np.linalg.cholesky(G)                    # rows are unit vectors with overlap dl
    w, v = np.linalg.eigh(L.T@L); o = v[:, -1]
    p = (L@o)**2                                 # W(E_i)
    print(f"  n={n}: W(E_i)={p.min():.4f}, |E_iE_j|={dl:.4f}, yes then yes={p[0]*dl**2:.4f},"
          f" bound {2*((n-2)/(4*(n-1)))**2:.4f}")

print("N5. How far from exclusive must nearly sharp chain questions be? (e=0, sharpness s=delta)")
f = lambda d: d/2+1.5*np.sqrt(d*(1+d))-np.sqrt(.25-d)
print("  delta >=", round(brentq(f, 1e-6, .2), 4))

print("N4. States needed: copies with correlation C(r)=r/sinh r, all directions at rapidity h")
x, wt = leggauss(4000)
def corr(r): return np.where(r < 1e-6, 1, r/np.sinh(np.maximum(r, 1e-6)))
def lam(h, J):
    """eigenvalues of the correlation kernel on the sphere, from the explicit light-ray wave"""
    # substitute to resolve the peak: t=cos(theta), use variable u with cosh h - t sinh h = exp(u)
    u = h*x; t = (np.cosh(h)-np.exp(u))/np.sinh(h); jac = np.exp(u)/np.sinh(h)*h
    P = legvander(np.clip(t, -1, 1), J)
    q = .5*((wt*jac*np.exp(-u))[:, None]*P).sum(0)
    return q**2
for h in (1., 2., 3., 4., 5.):
    J = int(6*np.exp(h))+20; l = lam(h, J); k = 2*np.arange(J+1)+1
    avg = (h/np.sinh(h))**2
    rr = np.linspace(0, 2*h, 200001); num = np.trapezoid(corr(rr)*np.sinh(rr), rr)/(2*np.sinh(h)**2)
    assert abs(num-avg) < 1e-6 and abs(l[0]-avg) < 1e-8 and l.max() <= avg+1e-12 and abs((l*k).sum()-1) < 1e-4
    row = []
    for e in (.1, .01, .001):
        tail = 1-np.cumsum(l*k); j = int(np.argmax(tail <= e)); K = (j+1)**2
        low = ((-e+np.sqrt(e*e+4*avg))/(2*avg))**2   # K*avg + sqrt(K)*e >= 1
        hs = np.sqrt((l[j+1:]**2*k[j+1:]).sum())
        assert K >= low
        row.append(f"e={e}: {low:.0f} to {K+1}")
    print(f"  h={h:g}, sinh^2(h)/h^2={1/avg:.1f};  D between  " + ";  ".join(row))

print("   Random projection (Johnson-Lindenstrauss) of boosted copies at h=5")
h = 5.; J = 300
def wave(U):  # U: unit directions; coefficients on a grid of light rays
    return (np.cosh(h)-np.sinh(h)*U@R.T)**-1*np.sqrt(W)
# exact Gram from C is enough: draw K Gaussian features with that covariance
n = 1500; U = rng.normal(size=(n, 3)); U /= np.linalg.norm(U, axis=1)[:, None]
rap = h*rng.random(n)**(1/3)*0+np.arccosh(1+rng.random(n)*(np.cosh(h)-1))
ch = np.cosh(rap)[:, None]*np.cosh(rap)-np.sinh(rap)[:, None]*np.sinh(rap)*(U@U.T)
G = corr(np.arccosh(np.maximum(ch, 1))); np.fill_diagonal(G, 1)
w, v = np.linalg.eigh(G); S = v*np.sqrt(np.maximum(w, 0))
for K in (100, 400, 1600):
    A = S@rng.normal(size=(n, K))/np.sqrt(K); E = A@A.T-G
    print(f"  {n} observers, K={K}: worst error {abs(E).max():.3f}, rms {E.std():.3f}; copies span {np.sum(w>1e-3)} dims")

print("N1. Counterexample (g): exact finite-dimensional action of a dense group of boosts")
for p in (3, 5, 7):
    inv4 = pow(4, -1, p)
    B = np.eye(4, dtype=int); B[0,0]=B[1,1]=5*inv4%p; B[0,1]=B[1,0]=3*inv4%p
    Rz = np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1]])%p
    Rx = np.array([[1,0,0,0],[0,1,0,0],[0,0,0,-1],[0,0,1,0]])%p
    seen = {tuple(np.eye(4, dtype=int).ravel())}; todo = list(seen)
    while todo:
        g = np.array(todo.pop()).reshape(4, 4)
        for s in (B, Rz, Rx):
            k = tuple((g@s%p).ravel())
            if k not in seen: seen.add(k); todo.append(k)
    orb = {(1,0,0,0)}; todo = list(orb)
    while todo:
        a = np.array(todo.pop())
        for s in (B, Rz, Rx):
            k = tuple(s@a%p)
            if k not in orb: orb.add(k); todo.append(k)
    print(f"  mod {p}: 0.6c boosts and quarter turns generate {len(seen)} elements, acting on {len(orb)} 'velocities'")
