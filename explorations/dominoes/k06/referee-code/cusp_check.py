"""Blind check of the 'smoothed cusp' potential of arXiv:2612.03968, Eq. (cusp).

Written from the paper's TeX and arXiv:2507.15522 only, before opening this
folder's own cusp.py. Reduced Planck units; N = e-folds; the overall height V0
of the potential drops out of the background and is fixed by A_s.

  background : phi'' = -(3 - phi'^2/2)(phi' + V'/V), exact, to eps = 1
  modes      : R'' + (3 - eps + dln eps/dN) R' + (k/aH)^2 R = 0, plus tensors
  lambda_1   : d phi = -(V'/V) dN + (H/2pi) dW (Ito), absorbing at both ends,
               by (a) finite differences, (b) node-counting shooting,
               (c) a lower bound min W, W the Schroedinger-form potential
  momentum   : d phi = p dN + (H/2pi) dW, dp = -3(p + V'/V) dN

Usage: python cusp_check.py [quick] [0.45|0.55|0.60 ...]
('quick' skips the peak of the spectrum; naming thresholds runs only those rows)
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

L, D, E = 1.23, 3e-4, 0.0272
AS = 2.1e-9
ROWS = [(0.45, 2.23e-4, 1.090, 0.065, 3.9e-3),
        (0.55, 1.285e-4, 0.976, 0.031, 5.5e-3),
        (0.60, 1.12e-4, 0.907, 0.033, 7.8e-3)]


def pot(p, a):
    """V, V', V'' with V0 = 1."""
    x = p/L - 1
    s = np.sqrt(x*x + D*D)
    y = x*(s - D) + np.sqrt(1 + D*D) - D + a*(x + 1)
    y1 = (s - D + x*x/s + a)/L
    y2 = (3*x/s - x**3/s**3)/L**2
    g = 1/(1 + np.exp(-8*(p - 3.65)))
    V = 1 - (1 + y)**-2 + E*g
    V1 = 2*(1 + y)**-3*y1 + 8*E*g*(1 - g)
    V2 = 2*(1+y)**-3*y2 - 6*(1+y)**-4*y1**2 + 64*E*g*(1-g)*(1-2*g)
    return V, V1, V2


def rhs(N, z, a):
    V, V1, _ = pot(z[0], a)
    return [z[1], -(3 - z[1]**2/2)*(z[1] + V1/V)]


def background(a, phi0=4.6):
    V, V1, _ = pot(phi0, a)
    end = lambda N, z, a: z[1]**2/2 - 1
    end.terminal = True
    s = solve_ivp(rhs, (0, 400), [phi0, -V1/V], args=(a,), events=end, rtol=1e-12,
                  atol=1e-15, dense_output=True, method="DOP853", max_step=0.1)
    return s.sol, s.t[-1]


def lnaH(N, z, a):
    return N + 0.5*np.log(pot(z[0], a)[0]/(3 - z[1]**2/2))


def mode(sol, Nend, a, lnk, tensor=False, ratio=200.):
    """Power at the end of inflation, for V0 = 1."""
    f = lambda N: lnk - lnaH(N, sol(N), a) - np.log(ratio)
    N0 = brentq(f, 0, Nend)
    p, v = sol(N0)
    k = np.exp(lnk)
    dv = rhs(0, [p, v], a)[1]
    A = 1/(np.exp(N0)*np.sqrt(2*k))*(1 if tensor else 1/v)
    B = A*(-1 - (0 if tensor else dv/v) - 1j*ratio)

    def f(N, z):
        p, v, r, i, dr, di = z
        V, V1, _ = pot(p, a)
        h2 = V/(3 - v*v/2)
        dv = -(3 - v*v/2)*(v + V1/V)
        c = 3 - v*v/2 + (0 if tensor else 2*dv/v)
        w = np.exp(2*(lnk - N))/h2
        return [v, dv, dr, di, -c*dr - w*r, -c*di - w*i]
    s = solve_ivp(f, (N0, Nend), [p, v, A, 0, B.real, B.imag], rtol=1e-9,
                  atol=[1e-14, 1e-14] + [abs(A)*1e-12]*4, method="DOP853")
    return k**3/(2*np.pi**2)*(s.y[2, -1]**2 + s.y[3, -1]**2)*(8 if tensor else 1)


# ---- slow-roll Fokker-Planck operator -------------------------------------
def W_of(p, a, V0):
    """L = -1/2 d^2/dy^2 + W after dy = dphi/sigma; sigma = sqrt(V0 V/3)/2pi."""
    V, V1, V2 = pot(p, a)
    s = np.sqrt(V0*V/3)/(2*np.pi)
    s1 = s*V1/(2*V)
    s2 = s*(V2/(2*V) - V1**2/(4*V*V))
    b = -V1/(V*s) - s1/2                      # drift of y
    by = s*(-(V2/V - V1**2/V**2)/s + V1*s1/(V*s*s) - s2/2)
    return b*b/2 + by/2, s


def lam_fd(a, V0, lo, hi, n=40001):
    """Graded grid phi = L + c sinh(t); symmetric finite differences."""
    c = 3e-5
    t = np.linspace(np.arcsinh((lo-L)/c), np.arcsinh((hi-L)/c), n)
    p = L + c*np.sinh(t)
    W, s = W_of(p, a, V0)
    y = np.diff(p)/(0.5*(s[1:] + s[:-1]))
    m = 0.5*(y[1:] + y[:-1])
    d = 0.5*(1/y[1:] + 1/y[:-1])/m + W[1:-1]
    e = -0.5/y[1:-1]/np.sqrt(m[1:]*m[:-1])
    w, u = eigh_tridiagonal(d, e, select="i", select_range=(0, 1))
    pk = p[1:-1][np.argmax(np.abs(u[:, 0])/np.sqrt(m))]
    return w[0], w[1], W.min(), p[W.argmin()], pk


def lam_shoot(a, V0, lo, hi, tol=1e-5):
    """Sturm bracket: a solution started at the wall has a node iff lam > lam_1."""
    s0 = W_of(L, a, V0)[1]

    def nodes(lam):
        # Pruefer angle, q = phi/s0. Node when theta reaches pi.
        def f(q, th):
            W, s = W_of(q*s0, a, V0)
            r = s0/s
            S, C = np.sin(th), np.cos(th)
            return r*(C*C + 2*(lam - W)*S*S)
        ev = lambda q, th: th[0] - np.pi
        ev.terminal = True
        # Outside this window W > 1.5 lam, so no node can form or be lost there.
        w = 4e-4
        g = np.r_[np.linspace(lo, L-w, 200001), np.linspace(L+w, hi, 200001)]
        assert W_of(g, a, V0)[0].min() > 1.2*lam
        k = np.sqrt(2*(W_of(L-w, a, V0)[0] - lam))
        z = solve_ivp(f, ((L-w)/s0, (L+w)/s0), [np.arctan(1/k)], events=ev,
                      method="LSODA", rtol=1e-9, atol=1e-11, max_step=2.)
        if len(z.t_events[0]):
            return True
        th = z.y[0, -1]                       # decaying tail to the right?
        return bool(th > np.pi - np.arctan(1/np.sqrt(2*(W_of(L+w, a, V0)[0]-lam))))
    x = W_of(np.linspace(L-2e-4, L+2e-4, 40001), a, V0)[0].min()
    y = x + 2
    assert not nodes(x) and nodes(y)
    while y - x > tol*y:
        m = (x + y)/2
        x, y = (x, m) if nodes(m) else (m, y)
    return x, y


def lam_momentum(a, V0, npart=5000, T=60., dt=0.005, seed=1):
    """Phase space (phi, p). With z = phi + p/3, theta = v0/sig^2 and f = e^{theta z} g
    the generator becomes a mild process (drift -(v-v0) in z) killed at rate
    theta v - theta^2 sig^2/2, so lambda = that rate's long-run average under a
    population that is resampled as it is killed. The rate's minimum over phi is
    a lower bound on lambda in phase space (H's tiny dependence on p neglected)."""
    rng = np.random.default_rng(seed)
    V, V1, _ = pot(L, a)
    v0, s0 = V1/V, np.sqrt(V0*V/3)/(2*np.pi)
    th = v0/s0**2
    out = []
    for mom in (False, True):
        z = np.full(npart, L - (v0/3 if mom else 0)); p = np.full(npart, -v0)
        acc, n = 0., 0
        for i in range(int(T/dt)):
            ph = z - p/3 if mom else z
            V, V1, _ = pot(ph, a)
            v, s = V1/V, np.sqrt(V0*V/3)/(2*np.pi)
            kill = th*v - 0.5*th*th*s*s
            w = np.exp(-(kill - 0.5*v0*th)*dt)
            if i*dt > T/4:
                acc += -np.log(w.mean())/dt; n += 1
            z = z + (-v + th*s*s)*dt + s*np.sqrt(dt)*rng.standard_normal(npart)
            p = p - 3*(p + v)*dt
            c = np.cumsum(w); c /= c[-1]
            j = np.searchsorted(c, (np.arange(npart) + rng.random())/npart)
            z, p = z[j], p[j]
        out.append(0.5*v0*th + acc/n)
    return out


def kill_bound(a, V0, lo, hi):
    V, V1, _ = pot(L, a)
    th = (V1/V)/(V0*V/3/(4*np.pi**2))
    p = np.r_[np.linspace(lo, hi, 400001), L + 3e-5*np.sinh(np.linspace(-9, 9, 40001))]
    p = p[(p > lo) & (p < hi)]
    V, V1, _ = pot(p, a)
    return (th*V1/V - 0.5*th*th*V0*V/3/(4*np.pi**2)).min()


def mode_noise(sol, Ne, Np, a, V0, sc):
    """Field noise from the modes at k = sc aH along the background path, flat gauge
    (delta phi = R phi'), in units of H/2pi, and the smallest (V'/V)^2/(2 sigma^2)."""
    out = []
    t = np.linspace(Np, Ne, 200001)
    Nc = t[np.argmin(abs(sol(t)[0] - L))]     # the cusp is crossed fast: sample it finely
    for N in np.r_[np.linspace(Np + 5, Ne - 3, 40), Nc + np.linspace(-1, 2, 61)]:
        ph, v = sol(N)
        P = mode(sol, N, a, lnaH(N, sol(N), a) + np.log(sc), ratio=60.)*v*v
        V, V1, _ = pot(ph, a)
        out.append((ph, np.sqrt(P*12*np.pi**2/V), (V1/V)**2/(2*V0*P)))
    out = np.array(out)
    return out[out[:, 2].argmin()]


def main():
    quick = "quick" in sys.argv
    pick = [float(q) for q in sys.argv[1:] if q != "quick"]
    for Cc, a, ns_t, r_t, pk_t in [q for q in ROWS if not pick or q[0] in pick]:
        sol, Ne = background(a)
        Np = Ne - 60
        zp, ze = sol(Np), sol(Ne)
        N = np.linspace(Np, Ne, 60001)
        ph, v = sol(N)
        V, V1, _ = pot(ph, a)
        eta = 2*(-(3 - v*v/2)*(v + V1/V))/v
        lk = lnaH(Np, zp, a)
        P0 = mode(sol, Ne, a, lk)
        dl = 0.025
        ns = 1 + np.log(mode(sol, Ne, a, lk+dl)/mode(sol, Ne, a, lk-dl))/(2*dl)
        r = mode(sol, Ne, a, lk, True)/P0
        V0 = AS/P0
        print(f"\nC_c={Cc} a={a:.4g}: N_total={Ne:.2f} phi_*={zp[0]:.4f} phi_end={ze[0]:.4f}")
        print(f"  eta_min={eta[N < Ne-1].min():.3f}  e-folds with |eta+1|<0.1: {np.sum(abs(eta+1)<.1)*(N[1]-N[0]):.1f}")
        print(f"  n_s={ns:.4f} (paper {ns_t})  r={r:.4f} (paper {r_t})  V0={V0:.4e}  H_*={np.sqrt(V0*pot(zp[0],a)[0]/(3-zp[1]**2/2)):.3e}")
        g = np.r_[np.linspace(ze[0], zp[0], 2000001), L + np.linspace(-2e-3, 2e-3, 400001)]
        VV, G, _ = pot(g, a)
        i = np.argmin(G)
        print(f"  min V' on [end,pivot] = {G[i]:.4e} at phi={g[i]:.5f} -> monotonic: {G.min() > 0}")
        i = np.argmin(G/VV)
        print(f"  min V'/V = {(G/VV)[i]:.4e}; slow-roll P there = {V0*VV[i]**3/(12*np.pi**2*G[i]**2):.3e}")
        if not quick:
            Nc = N[np.argmin(abs(ph - L))]
            lc = lnaH(Nc, sol(Nc), a)
            x = lc + np.arange(-7, 6, 0.5)
            P = np.array([mode(sol, Ne, a, q, ratio=100.) for q in x])*V0
            i = P.argmax(); x = np.linspace(x[i-1], x[i+1], 11)
            P = np.array([mode(sol, Ne, a, q, ratio=100.) for q in x])*V0
            print(f"  peak P={P.max():.3e} (paper {pk_t:.1e}) at ln(k/k*)={x[P.argmax()]-lk:.2f}")
        lo, hi = ze[0], zp[0]
        res = [lam_fd(a, V0, lo, hi, n) for n in (20001, 40001)]
        l1, l2, wm, pw, pk = res[1]
        x, y = lam_shoot(a, V0, lo, hi)
        print(f"  lambda_1: FD {res[0][0]:.4f}, {l1:.4f}; shooting bracket [{x:.4f}, {y:.4f}]; lower bound min W={wm:.4f}")
        print(f"            lambda_2={l2:.4f}; eigenfunction centred at phi-L={pk-L:.2e}")
        m = lam_momentum(a, V0)
        print(f"  population method: without momentum {m[0]:.4f}, with {m[1]:.4f}; phase-space lower bound {kill_bound(a, V0, lo, hi):.4f}")
        f = lambda c: lam_fd(a, V0*c, lo, hi, 20001)[0]
        print("  lambda_1 with V0 x " + ", ".join(f"{c}: {f(c):.2f}" for c in (.5, .9, .97, 1.03, 1.1, 2)))
        cc = np.exp(brentq(lambda q: f(np.exp(q)) - 3, 0, 8))
        ac = brentq(lambda q: lam_fd(q, V0, lo, hi, 20001)[0] - 3, 1e-6, a)
        if not quick:
            V, V1, V2 = pot(zp[0], a)
            V0s = AS*12*np.pi**2*V1**2/V**3
            print(f"  slow-roll shortcuts: n_s={1-3*(V1/V)**2+2*V2/V:.3f}, height {V0s/V0:.3f} x exact, lambda_1={f(V0s/V0):.2f}")
            for sc in (0.5, 0.1, 0.01):
                o = mode_noise(sol, Ne, Np, a, V0, sc)
                print(f"  noise from modes at k={sc}aH: lowest (V'/V)^2/2sigma^2 = {o[2]:.1f} at phi={o[0]:.4f}, sigma={o[1]:.2f} H/2pi")
        q = np.linspace(hi, 60, 400001)
        q = q[W_of(q, a, V0)[0] < 3]
        print(f"  above the pivot (outside the range asked about) W drops below 3 at phi={q[0]:.1f}" if len(q) else "  W stays above 3 up to phi=60")
        print(f"  lambda_1 = 3 needs V0 x {cc:.1f}, or a = {ac:.3e} at fixed V0")


if __name__ == "__main__":
    main()
