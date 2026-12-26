"""Can evenly spaced levels look like an ordinary black hole until T? Tests Theorem 4 of PROOF.md.

K(t) is how far the horizon's coordinate has moved a time t after a unit kick, in the frame turning
with the horizon. An ordinary horizon stays moved: K = 1. A ladder with lines at whole multiples of D
must obey K(T-t) = -conj(K(t)), if the state is stationary and the coordinate's matrix elements between
levels are finite. (Its spread may still grow without limit as lines are added.) Units: T = 1 unless stated. No data, no network.
"""
import csv, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np

OMEGA_H_HZ = 2*0.19320/(2*np.pi*67.93*4.925490947e-6)      # m Omega/2 pi for m = 2, GW250114 remnant
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


def random_ladder(seed, levels=9, hidden=5, g=0.0):
    """Worst break of the identity, and Re K(T/2), for a random ladder, coordinate and state."""
    r = np.random.default_rng(seed)
    n = np.repeat(np.arange(levels), r.integers(1, hidden + 1, levels))
    N = len(n); E = 2*np.pi*n                       # hbar = 1, D = 2 pi, so T = 1
    x = r.standard_normal((N, N)) + 1j*r.standard_normal((N, N))   # not Hermitian: carries spin m
    p = r.random(N); p /= p.sum()                   # any stationary state, not only thermal
    w = 1j*(p[:, None] - p[None, :])*abs(x)**2
    dE = E[:, None] - E[None, :]
    K = lambda t: (w*np.exp(1j*dE*t)).sum()*np.exp(-g*abs(t))
    size = np.sqrt((abs(w)**2).sum())
    brk = max(abs(K(1 - t)*np.exp(g*(1 - 2*t)) + np.conj(K(t))) for t in np.linspace(.01, .99, 33))
    return brk/size, abs(K(.5).real)/size


def impulse(Kf, N=2000, periods=1.0):
    """Returned signal r after a unit pulse, from K alone, by stepping 1 - rho = K + K*r in time."""
    P = int(N*periods); dt = 1/N; t = (np.arange(P + 1))*dt
    K = np.array([Kf(s) for s in t], complex); r = np.zeros(P, complex)   # r[j] is the area in cell j
    for i in range(P):
        # at the end of cell i: 1 - sum r = K[i+1] + sum_j r_j K(t - t_j), midpoint rule
        mid = (K[1:i+1] + K[:i])/2
        r[i] = (1 - K[i+1] - r[:i].sum() - (r[:i]*mid[::-1]).sum())/(1 + (K[0] + K[1])/2)
    return t[1:], r


def smallest_return(cells=24, seed=0, start=None):
    """Least total |r| before T/2 that still brings Re K(T/2) to 0. A search, not a proof."""
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    def unpack(v): return v[:cells] + 1j*v[cells:]
    def ReK(v):
        r = unpack(v); y = np.zeros(cells, complex)      # Y = (1-R)/(1+R) as a power series
        a = r.copy(); a[0] += 1; b = -r; b[0] += 1
        for i in range(cells): y[i] = (b[i] - (a[1:i+1]*y[:i][::-1]).sum())/a[0]
        return y.sum().real
    f = lambda v: np.sqrt(v[:cells]**2 + v[cells:]**2 + 1e-10).sum()
    v0 = rng.standard_normal(2*cells)*.04
    s = minimize(f, v0, constraints={"type": "eq", "fun": ReK}, method="SLSQP", options={"maxiter": 400})
    return f(s.x), abs(ReK(s.x))


def one_step_bound(seed, cells=40):
    """Random real return r of total size below 1. Smallest G - (1 - total) over time, G = (1 + K)/2.
    The second referee's proof says this is never negative."""
    g = np.random.default_rng(seed)
    r = g.standard_normal(cells)*g.random(cells)**g.integers(0, 9); r *= g.uniform(.05, .999)/abs(r).sum()
    h = np.zeros(cells); h[0] = 1/(1 + r[0])
    for i in range(1, cells): h[i] = -(r[1:i+1]*h[:i][::-1]).sum()/(1 + r[0])
    return (np.cumsum(h) - 1 + np.cumsum(abs(r))).min()


def least_complex(rho=.5, cells=32, starts=20, seed=0):
    """Least Re G by T/2 for a complex return of total size rho. A search, not a proof."""
    from scipy.optimize import minimize
    g = np.random.default_rng(seed)
    def f(v):
        w = v[:cells]**2; a = rho*w/w.sum(); e = np.exp(1j*v[cells:]); r = a*e; h = np.zeros(cells, complex); h[0] = 1/(1 + r[0])
        for i in range(1, cells): h[i] = -(r[1:i+1] @ h[:i][::-1])/(1 + r[0])
        c = np.cumsum(np.convolve(h, h)[:cells])[::-1]; ga = -(c*e).real
        return h.sum().real, np.concatenate([(ga - ga @ a/rho)*rho*2*v[:cells]/w.sum(), -(c*1j*r).real])
    x0 = lambda: np.concatenate([g.standard_normal(cells), g.normal(0, g.choice([.3, 1, 3]), cells)])
    return min(minimize(f, x0(), jac=True, method="L-BFGS-B", options={"maxiter": 1500}).fun for _ in range(starts))


def half_offset(n=200000):
    """Lines at (n + 1/2)D with strengths 1/(pi(n + 1/2)): K inside (0, T) and just after T."""
    k = np.arange(-n, n) + .5
    return [float((np.sin(2*np.pi*k*t)/(np.pi*k)).sum()) for t in (.1, .5, .9, 1.1)]


def moving_state(seed, levels=8):
    """Not stationary. Break of K(T/2; kick at t0) = -conj K(T/2; kick at t0 - T/2), and Re K(T/2) for one kick."""
    r = np.random.default_rng(seed); E = 2*np.pi*np.arange(levels)
    x = r.standard_normal((levels,)*2) + 1j*r.standard_normal((levels,)*2)
    v = r.standard_normal(levels) + 1j*r.standard_normal(levels); v /= np.linalg.norm(v)
    X = lambda t: np.exp(1j*E*t)[:, None]*x*np.exp(-1j*E*t)[None, :]
    K = lambda t, t0: 1j*np.vdot(v, (X(t0 + t) @ X(t0).conj().T - X(t0).conj().T @ X(t0 + t)) @ v)
    return abs(K(.5, .3) + np.conj(K(.5, -.2))), abs(K(.5, .3).real)


def early_tone(alpha):
    """What an ordinary ringdown gets back before T, equal lines, no zero line, sharp levels: share of energy,
    greatest height after the first T/10 as a share of the wave's greatest height, and the frequency of its strongest part in Hz."""
    t, b, o, T_ms = send(alpha, False); m = t < 1; E = (abs(b)**2).sum(); late = m & (t > .1)
    S = np.fft.fft(o[m], 8*m.sum()); f = -np.fft.fftfreq(len(S), t[1])*1e3/T_ms; P = abs(S)**2
    pk = f[np.argmax(P)]
    return (abs(o[m])**2).sum()/E, abs(o[m]).max()/abs(b).max(), abs(o[late]).max()/abs(b).max(), OMEGA_H_HZ + pk


def send(alpha, zero, delta=0.0, ratio=0.0, periods=40, N=2**20):
    """(2,2) ringdown at GW250114's mass and spin sent in. Returns time/T, the wave sent, the wave back, and T in ms.
    zero: line at zero area change present; delta: that line split into two slow ones at +-delta;
    ratio: level width over spacing."""
    x, ms = .6451*8*np.pi/alpha, 248.46/alpha          # carrier in spacings, T in ms
    tau, w0 = 4.057/ms, 2*np.pi*x
    dt = periods/N; t = np.arange(N)*dt
    b = np.exp(-1j*w0*t - t/tau)*(1 - np.exp(-t/(.3*tau)))
    s0 = 6/periods                                       # shift off the real axis, so wrap-round is e^-6
    om = 2*np.pi*np.fft.fftfreq(N, dt)                   # time factor exp(-i om t)
    s = s0 - 1j*om                                       # Laplace variable
    B = np.fft.ifft(b*np.exp(-s0*t))*N
    g = 2*np.pi*ratio; q = np.exp(-s - g)
    Y = (1 + q)/(1 - q)
    if not zero: Y = Y - 2/(s + g)
    if delta: Y = Y + 2*(s + g)/((s + g)**2 + delta**2)
    o = np.fft.fft((1 - Y)/(1 + Y)*B)/N*np.exp(s0*t)
    return t, b, o, ms


def ringdown(alpha, zero, **kw):
    """Amplitude back before T and from T to 2T, then the best match to a plain delayed copy (what
    2610.12429 searched for) over delays above T/4, and that delay."""
    t, b, o, _ = send(alpha, zero, **kw); N = len(t)
    E = (abs(b)**2).sum(); amp = lambda m: float(np.sqrt((abs(o[m])**2).sum()/E))
    n = 2*N; C = np.fft.ifft(np.fft.fft(o*(t < 6), n)*np.conj(np.fft.fft(b, n)))[:N]/E
    k = (t > .25) & (t < 3); j = np.argmax(abs(C)*k)
    return amp(t < 1), amp((t >= 1) & (t < 2)), float(abs(C[j])), float(t[j])


def _ring(job):
    a, kw = job
    return ringdown(a, **kw)


def main(workers=3):
    """The slow parts don't depend on each other, so they run side by side. Results don't depend on `workers`."""
    with ProcessPoolExecutor(workers) as pool: return _main(pool)


def _main(pool):
    out = {}
    f_complex = pool.submit(least_complex)                      # the longest single job goes first
    f_small = [pool.submit(smallest_return, seed=s) for s in range(12)]
    f_real = pool.map(one_step_bound, range(3000), chunksize=250)
    out["identity"] = max(max(random_ladder(s, g=g)) for s in range(40) for g in (0., .7, 3.))
    saw = lambda t: 1 - 2*(t % 1.) if t % 1. else (1. if t == 0 else 0.)
    square = lambda t: 1. if t % 1. < .5 - 1e-9 else -1.
    t, r = impulse(saw); h = t <= .5 + 1e-9
    out["bounded comb: total |return| by T/2, by T"] = (abs(r[h]).sum(), abs(r).sum())
    t, r = impulse(square)
    out["odd lines only: total |return| before T/2, just after"] = (abs(r[t < .499]).sum(), abs(r[t < .502]).sum())
    out["smallest found, 12 starts"] = min((f.result() for f in f_small), key=lambda z: z[0] if z[1] < 1e-6 else 9)
    out["real r: least G - (1 - total), 3000 random"] = min(f_real)
    out["complex r of total 1/2: least Re G"] = f_complex.result()
    out["lines at (n+1/2)D: K at 0.1, 0.5, 0.9, 1.1 T"] = half_offset()
    out["changing state: break of the two-kick identity"] = max(moving_state(k)[0] for k in range(40))
    out["changing state: largest Re K(T/2) for one kick"] = max(moving_state(k)[1] for k in range(40))
    for n, a in (("4 ln 2", 4*np.log(2)), ("4 ln 3", 4*np.log(3)), ("8 ln 2", 8*np.log(2)), ("8 pi", 8*np.pi)):
        out[f"early return, {n}: energy share, peak height, height after T/10, frequency"] = tuple(round(float(v), 3) for v in early_tone(a))
    jobs = []
    for name, a in (("8 pi", 8*np.pi), ("20.7", 20.7), ("8 ln 2", 8*np.log(2)), ("4 ln 3", 4*np.log(3)), ("4 ln 2", 4*np.log(2))):
        for lab, kw in (("zero line present", dict(zero=True)), ("zero line absent", dict(zero=False)),
                        ("absent, published widths", dict(zero=False, ratio=.3645/a))):
            jobs.append((name, lab, a, kw))
    for d in (3., 1., .3, .1):
        jobs.append(("8 pi", f"absent, slow pair at delta T = {d}", 8*np.pi, dict(zero=False, delta=d)))
    rows = [[n, l, *(round(v, 3) for v in x)] for (n, l, _, _), x in zip(jobs, pool.map(_ring, [j[2:] for j in jobs]))]
    with open(os.path.join(OUT, "zero_line.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["step", "case", "back_before_T", "back_T_to_2T", "best_match_to_delayed_copy", "at_delay_over_T"]); w.writerows(rows)
    return out, rows


if __name__ == "__main__":
    o, rows = main()
    for k, v in o.items(): print(k, v)
    for r in rows: print(r)
