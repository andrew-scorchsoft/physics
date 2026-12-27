"""Second referee, part B: the packet count (Lemma 2, K and C of joint-kicks/PROOF.md section 4). Own code."""
import numpy as np
rng = np.random.default_rng(3); m = 1.
print("1. Three dimensions: does (k_perp, p_z + v E) stay in a cube of side 2 m e^rho, one to one?")
for rho in (.3, 1., 2.):
    r = rho*rng.uniform(size=400000)**.4; u = rng.normal(size=(400000, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    p = np.sinh(r)[:, None]*u; E = np.cosh(r); top = 0; J = 9
    for v in (0, .5, .9, 1.):
        kz = p[:, 2] + v*E; top = max(top, abs(kz).max(), abs(p[:, :2]).max()); J = min(J, (1 + v*p[:, 2]/E).min())
    print(f"   rho={rho}: largest |k| / (m e^rho) = {top/np.exp(rho):.4f} <= 1; least Jacobian / (1 - tanh rho) = {J/(1 - np.tanh(rho)):.3f} >= 1")
print("2. One dimension, packets built and summed directly in momentum p, against the formula for C")
def packet(M):
    p = np.linspace(-1.9, 1.9, M); dp = p[1] - p[0]; E = np.hypot(1, p)
    P0, P1 = E[:, None] + E, p[:, None] + p; q = ((P0 - 3)/.6)**2; w = (P1/.6)**2
    f = np.where((q < 1) & (w < 1), np.exp(-1/np.clip(1 - q, 1e-9, 1) - 1/np.clip(1 - w, 1e-9, 1)), 0.)
    mu = dp/(2*E); A = np.sqrt(mu)[:, None]*f*np.sqrt(mu); s, V = np.linalg.eigh(A); return p, E, mu, (V*abs(s))@V.T
for M in (601, 1001):
    p, E, mu, W = packet(M); d = np.diag(W)/mu; on = d > 1e-12*d.max(); rho = np.arcsinh(abs(p[on]).max()); l = np.pi/np.exp(rho)
    C = 2*np.pi/l*(d/(2*E*(1 - np.tanh(rho)))).max(); out = []
    for v in (0, .9, .999999):
        k = p + v*E; n = np.arange(-300, 301); Ph = np.exp(1j*l*np.outer(k, n)); out.append(np.linalg.eigvalsh(W*(Ph@Ph.conj().T))[-1])
    print(f"   grid {M}: largest eigenvalue at v = 0, 0.9, 0.999999: {np.round(out, 3)}, formula C = {C:.3f}")
print("3. Greedy packing of velocities in 3 dimensions against K's boost factor")
D = 1.2; B = np.pi*(np.sinh(2*D) - 2*D)
for top in (2., 3., 3.6):
    # points uniform in hyperbolic volume up to rapidity 'top'
    e = np.linspace(0, top, 20001); cdf = (np.sinh(2*e) - 2*e)/(np.sinh(2*top) - 2*top); M = 60000
    r = np.interp(rng.uniform(size=M), cdf, e); u = rng.normal(size=(M, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    X = np.c_[np.cosh(r), np.sinh(r)[:, None]*u]; left = np.ones(M, bool); S = n = 0
    while left.any():
        i = np.flatnonzero(left)[0]; S += X[i, 0]; n += 1
        left &= (X[:, 0]*X[i, 0] - X[:, 1:]@X[i, 1:]) > np.cosh(D)
    G = np.cosh(top); print(f"   Gamma={G:5.1f}: {n} velocities, sum of gamma {S:.0f} >= bound {np.exp(-D)*4*np.pi/3*(G*G - 1)**1.5/B:.0f}")
