"""Final referee, check 2.  Section 5 of PROOF.md with fresh code (written before opening mix.py's functions for reuse; none are reused).

Differences from the authors' route: the vertex is built from R and theta (not from q and r); low spins are removed by a least-squares
fit of cubic polynomials on the sphere of directions (not spherical harmonics); F is applied with eta only, no projector theta, which is
legitimate if and only if the amplitude is conserved on both legs; the double pole is read off by a contour integral, not a limit.
m = 1 throughout.   Run: OMP_NUM_THREADS=1 python spin4.py   (about 40 s)"""
import numpy as np
from scipy.optimize import minimize
eta = np.diag([-1., 1, 1, 1]); rng = np.random.default_rng(20261227)
sq = lambda a: np.einsum('...i,ij,...j->...', a, eta, a)
x, wx = np.polynomial.legendre.leggauss(48); ph = np.arange(20)*2*np.pi/20+.1
c, f = [a.ravel() for a in np.meshgrid(x, ph, indexing='ij')]; W = np.repeat(wx, 20)/40    # average over directions
s_ = np.sqrt(1-c*c); DIR = np.stack([s_*np.cos(f), s_*np.sin(f), c], 1)
EX = [(a, b, d) for a in range(4) for b in range(4) for d in range(2) if a+b+d <= 3]          # cubic polynomials on n.n = 1
mono = lambda n: np.stack([n[:, 0]**a*n[:, 1]**b*n[:, 2]**d for a, b, d in EX], 1)
def vert(R, p, a):                                    # upper indices
    return 2*np.einsum('ni,nj->nij', R, R)+a/2*(sq(p)*eta-np.outer(p, p))
def offshell(R, p, a):
    """2RR + (a/2)(p^2 eta - pp) + eta(-(R^2+1+p^2/4)): the true vertex when one end is off shell"""
    return vert(R, p, a)-eta*(sq(R)+1+sq(p)/4)[:, None, None]
def amp(n, w, p1, p2, a):
    e = np.full((len(n), 1), w); q = np.sqrt(w*w-1); A, B = np.hstack([e, q*n]), np.hstack([e, -q*n]); X = 0; d = []
    for u, v in ((A, B), (B, A)):                     # p1 ends on u, p2 on v; line r = u-p1 = p2-v
        r = u-p1; d.append(1+sq(r))
        X = X+np.einsum('nij,nkl->nijkl', offshell(u-p1/2, p1, a), offshell(r-p2/2, p2, a))/d[-1][:, None, None, None, None]
    return X, d
def fit(X):
    M = mono(DIR); r = np.sqrt(W)[:, None]; return np.linalg.lstsq(M*r, (X*np.sqrt(W)[:, None, None, None, None]).reshape(len(M), -1), rcond=None)[0]
def cut(X, n, C): return X-(mono(n)@C).reshape(X.shape)
low = lambda X: np.einsum('nijkl,ia,jb,kc,ld->nabcd', X, eta, eta, eta, eta)
def parts(X):
    """[tt, tT, Tt, TT] with t = spin-2 form (A.B - trA trB/3), T = trA trB, at kicks 1 and 2"""
    XL = low(X); full = np.einsum('nijkl,nijkl->n', X, XL)
    t1 = np.einsum('nijkl,ij->nkl', X, eta); t2 = np.einsum('nijkl,kl->nij', X, eta)
    a1 = np.einsum('nkl,nmo,km,lo->n', t1, t1, eta, eta); a2 = np.einsum('nij,nmo,im,jo->n', t2, t2, eta, eta); b = np.einsum('nkl,kl->n', t1, eta)**2
    return np.stack([full-a1/3-a2/3+b/9, a2-b/3, a1-b/3, b])          # spin2-spin2, spin2-tr, tr-spin2, tr-tr
def tee(P, f1, f2): return f1[0]*f2[0]*P[0]-f1[0]*f2[1]/6*P[1]-f1[1]*f2[0]/6*P[2]+f1[1]*f2[1]/36*P[3]
def kick(w, w1, k, z=0.): return np.array([w1, 0, 0, k]), np.array([2*w-w1, 0, 0, -k])
def draw(lo=1e-3):
    w = 1+10**rng.uniform(-1.5, .7); w1 = rng.uniform(.3, 1.7)*w; return (w,)+kick(w, w1, max(w1, 2*w-w1)*(1+10**rng.uniform(np.log10(lo), 0)))
def Afun(Q2, g, a): b = 1-3*a; return (g[0]*(4+Q2)**2-g[1]/4*(4+b*Q2)**2)/6
if __name__ == "__main__":
    print("1. Conservation on each leg (largest |p.X|/|X|), curvature coupling a = 1-4 xi:")
    for a in (1., 1/3, -2.):
        w, p1, p2 = draw(.1); X, _ = amp(DIR, w, p1, p2, a); Y = cut(X, DIR, fit(X))
        dv = lambda Z, s, p: np.abs(np.einsum(s, Z, eta@p)).max()/np.abs(Z).max()
        print(f"   a={a:5.2f}: full X {dv(X,'nijkl,i->njkl',p1):.1e} {dv(X,'nijkl,k->nijl',p2):.1e};  spin>=4 only {dv(Y,'nijkl,i->njkl',p1):.1e} {dv(Y,'nijkl,k->nijl',p2):.1e}")
    print("2. d1+d2 = p1^2+p2^2+s, and the double pole by a contour integral, against A(p1)A(p2):")
    for _ in range(5):
        w, p1, p2 = draw(.05); a = rng.uniform(-3, 3); g1, g2 = rng.uniform(-3, 3, (2, 2)); X, d = amp(DIR, w, p1, p2, a); C = fit(X)
        assert np.allclose(d[0]+d[1], sq(p1)+sq(p2)+4*w*w)
        q, k = np.sqrt(w*w-1), p1[3]; slope = -2*q*k; c0 = (sq(p1)+2*w*p1[0])/(2*q*k)          # d1 = slope (c-c0)
        rad = .2*min(abs(c0-1), .5); th = np.arange(64)*2*np.pi/64; cc = c0+rad*np.exp(1j*th); ss = np.sqrt(1-cc*cc+0j); az = .7
        n = np.stack([ss*np.cos(az), ss*np.sin(az), cc], 1); Z, D = amp(n, w, p1, p2, a); Z = cut(Z, n, C)
        t = tee(parts(Z), g1, g2); assert np.allclose(D[0], slope*(cc-c0))
        lead = np.mean(t*(cc-c0)**2)*slope**2
        print(f"   w={w:5.2f} a={a:5.2f}: {lead.real: .6e}  {Afun(sq(p1),g1,a)*Afun(sq(p2),g2,a): .6e}   ratio-1 {abs(lead/(Afun(sq(p1),g1,a)*Afun(sq(p2),g2,a))-1):.0e}")
    print("3. Smallest direction-average of |t|/(|f(p1)||f(p2)|) over ALL real mixes at each kick (angles free and different), relative to the largest:")
    res = []
    for i in range(25):
        w, p1, p2 = draw(); a = [1., 1/3, 0., -1.5, 2.5][i % 5]; X, _ = amp(DIR, w, p1, p2, a); P = parts(cut(X, DIR, fit(X)))
        P = P*np.array([1, 1/6, 1/6, 1/36])[:, None]*np.array([1, -1, -1, 1])[:, None]
        h = lambda v: np.sum(W*np.abs(np.cos(v[0])*np.cos(v[1])*P[0]+np.cos(v[0])*np.sin(v[1])*P[1]+np.sin(v[0])*np.cos(v[1])*P[2]+np.sin(v[0])*np.sin(v[1])*P[3]))
        G = np.linspace(0, np.pi, 37)[:-1]; T = np.array([[h((u, v)) for v in G] for u in G]); j = np.unravel_index(T.argmin(), T.shape)
        m = minimize(h, (G[j[0]], G[j[1]]), method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-14*T.max(), maxiter=600)); res.append((m.fun/T.max(), a, w))
    res.sort(); print("   least five:", [(f"{r[0]:.1e}", f"a={r[1]:.2f}", f"w={r[2]:.2f}") for r in res[:5]])
