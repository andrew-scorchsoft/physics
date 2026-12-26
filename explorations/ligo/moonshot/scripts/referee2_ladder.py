"""Referee 2, independent checks of Claim T4 / C5. Written before reading PROOF.md.
Units: hbar = 1, T = 1 unless stated. C(t) = i<[x(t),x^+(0)]>, chi = theta(t) C(t), Y(t) = d chi/dt.
Ordinary horizon: C(t) = 1 for t>0.  R = (1-Y)/(1+Y).  G = 1/(1+R) integrated to t equals (1+C)/2."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(1)

def part_a():
    print("A. operator check: random finite ladders, random degeneracy, state, complex x")
    worst = [0, 0, 0]
    for _ in range(300):
        nlev = rng.integers(2, 7); deg = rng.integers(1, 4, nlev)
        E = 2*np.pi*np.concatenate([np.full(d, n) for n, d in enumerate(deg)]).astype(float)
        N = len(E)
        x = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
        def comm(t, s=0.):
            a = np.exp(1j*E*t)[:, None]*x*np.exp(-1j*E*t)[None]
            b = np.exp(1j*E*s)[:, None]*x*np.exp(-1j*E*s)[None]
            return 1j*(a@b.conj().T - b.conj().T@a)
        p = rng.random(N); p /= p.sum(); stat = np.diag(p)         # stationary, any populations
        g = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N)); ns = g@g.conj().T; ns /= np.trace(ns)
        sc = np.linalg.norm(x)**2
        worst[0] = max(worst[0], abs(np.trace(stat@comm(.5)).real)/sc)
        worst[1] = max(worst[1], abs(np.trace(ns@comm(.5)).real)/sc)          # not stationary
        t = .1234
        worst[2] = max(worst[2], abs(np.trace(ns@(comm(1-t) + comm(t-1, 0).conj().T)))/sc)
    print("   max |Re C(T/2)|/|x|^2 stationary %.1e ; non-stationary %.2e ; operator identity %.1e" % tuple(worst))

def G_last(r):
    N = len(r); G = np.empty(N+1, complex); G[0] = 1
    for k in range(1, N+1): G[k] = 1 - np.dot(r[:k], G[k-1::-1][:k])
    return G

def part_b():
    print("B. smallest sum|r| by T/2 given Re C(T/2)=0, i.e. Re G=1/2 (authors: 1/3).")
    for cplx in (False, True):
        for N in (1, 2, 3, 5, 8, 12):
            best = 9
            for trial in range(30 if N < 9 else 12):
                M = 2*N if cplx else N
                # positive parts u,v (r=u-v) for a smooth problem in the real case; smoothed modulus for complex
                if not cplx:
                    z0 = np.abs(rng.normal(size=2*N))/N/2
                    f = lambda z: z.sum(); un = lambda z: (z[:N]-z[N:]).astype(complex); bd = [(0, 2)]*(2*N)
                else:
                    z0 = rng.normal(size=M)/N/2
                    f = lambda z: np.sqrt(z[:N]**2+z[N:]**2+1e-12).sum(); un = lambda z: z[:N]+1j*z[N:]; bd = None
                s = minimize(f, z0, method="SLSQP", bounds=bd, options=dict(maxiter=400, ftol=1e-11),
                             constraints=dict(type="eq", fun=lambda z: G_last(un(z))[-1].real-.5))
                if s.success and abs(G_last(un(s.x))[-1].real-.5) < 1e-7: best = min(best, f(s.x))
            print("   %s N=%2d  min = %.6f" % ("complex" if cplx else "real   ", N, best))

def part_c():
    print("C. random test of Re G(t) >= 1 - rho(t)")
    for cplx in (False, True):
        w = {}
        for _ in range(60000):
            N = rng.integers(1, 9)
            r = rng.normal(size=N)*rng.random(N)**4 + (1j*rng.normal(size=N)*rng.random(N)**4 if cplx else 0)
            r = r/np.abs(r).sum()*rng.uniform(0, 1)
            m = (G_last(r).real[1:] - (1-np.cumsum(np.abs(r))))
            b = int(np.abs(r).sum()*10); w[b] = min(w.get(b, 9), m.min())
        print("  ", "complex" if cplx else "real", {round(k/10, 1): float("%.1e" % v) for k, v in sorted(w.items())})

def part_d():
    print("D. explicit ladders (all weights b_n >= 0), C(t)=sum b_n sin(2 pi n t), grid 4000 steps/T")
    N = 4000; t = (np.arange(N)+.5)/N
    for name, C in (("square: C=1 then -1 after T/2", np.where(t < .5, 1., -1.)),
                    ("two-step: 1, 0 near T/2, -1", np.where(t < .49, 1., np.where(t < .51, 0., -1.))),
                    ("sawtooth: C=1-2t/T", 1-2*t)):
        n = np.arange(1, 40); b = [2*np.mean(C*np.sin(2*np.pi*k*t)) for k in n]
        Gt = (1+C)/2; r = np.zeros(N)          # G = 1/(1+r): solve for r
        dG = np.diff(Gt, prepend=1.)
        for k in range(N): r[k] = -dG[k] - np.dot(r[:k], dG[k:0:-1]) 
        i = lambda T1: np.abs(r[:int(T1*N)]).sum()
        print("   %-32s min b_n %.1e  rho(just before T/2)=%.3f rho(.52T)=%.3f rho(T-)=%.3f" % (name, min(b), i(.4999), i(.52), i(1)))
if __name__ == "__main__":
    part_a(); part_b(); part_c(); part_d()
