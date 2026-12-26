"""Can evenly spaced levels look like an ordinary black hole until T? Tests Theorem 4 of PROOF.md.

K(t) is how far the horizon's coordinate has moved a time t after a unit kick, in the frame turning
with the horizon. An ordinary horizon stays moved: K = 1. An evenly spaced ladder with a coordinate
of finite spread must obey K(T-t) = -conj(K(t)). Units: T = 1 unless stated. No data, no network.
"""
import csv, os
import numpy as np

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


def ringdown(alpha, zero, delta=0.0, ratio=0.0, periods=40, N=2**20):
    """(2,2) ringdown at GW250114's mass and spin sent in. Amplitude back before T, from T to 2T, and the
    best match to a plain delayed copy (what 2610.12429 searched for), over delays above T/4.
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
    E = (abs(b)**2).sum(); amp = lambda m: float(np.sqrt((abs(o[m])**2).sum()/E))
    n = 2*N; C = np.fft.ifft(np.fft.fft(o*(t < 6), n)*np.conj(np.fft.fft(b, n)))[:N]/E
    k = (t > .25) & (t < 3); j = np.argmax(abs(C)*k)
    return amp(t < 1), amp((t >= 1) & (t < 2)), float(abs(C[j])), float(t[j])


def main():
    out = {}
    out["identity"] = max(max(random_ladder(s, g=g)) for s in range(40) for g in (0., .7, 3.))
    saw = lambda t: 1 - 2*(t % 1.) if t % 1. else (1. if t == 0 else 0.)
    square = lambda t: 1. if t % 1. < .5 - 1e-9 else -1.
    t, r = impulse(saw); h = t <= .5 + 1e-9
    out["bounded comb: total |return| by T/2, by T"] = (abs(r[h]).sum(), abs(r).sum())
    t, r = impulse(square)
    out["odd lines only: total |return| before T/2, just after"] = (abs(r[t < .499]).sum(), abs(r[t < .502]).sum())
    out["smallest found, 12 starts"] = min((smallest_return(seed=s) for s in range(12)), key=lambda z: z[0] if z[1] < 1e-6 else 9)
    rows = []
    for name, a in (("8 pi", 8*np.pi), ("20.7", 20.7), ("8 ln 2", 8*np.log(2)), ("4 ln 3", 4*np.log(3)), ("4 ln 2", 4*np.log(2))):
        for lab, kw in (("zero line present", dict(zero=True)), ("zero line absent", dict(zero=False)),
                        ("absent, published widths", dict(zero=False, ratio=.3645/a))):
            rows.append([name, lab, *(round(v, 3) for v in ringdown(a, **kw))])
    for d in (3., 1., .3, .1):
        rows.append(["8 pi", f"absent, slow pair at delta T = {d}", *(round(v, 3) for v in ringdown(8*np.pi, False, delta=d))])
    with open(os.path.join(OUT, "zero_line.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["step", "case", "back_before_T", "back_T_to_2T", "best_match_to_delayed_copy", "at_delay_over_T"]); w.writerows(rows)
    return out, rows


if __name__ == "__main__":
    o, rows = main()
    for k, v in o.items(): print(k, v)
    for r in rows: print(r)
