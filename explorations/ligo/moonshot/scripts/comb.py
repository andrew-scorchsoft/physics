"""Tests of PROOF.md: what does a comb of evenly spaced lines send back, and when?

1. A time-domain simulation of a wave hitting N evenly spaced oscillators. It never uses the
   reflection formula, so it is an independent check on Theorem 1.
2. The counterexample to the first version of the lemma (absorption alone fixes no delay).
3. The time-domain identities for energy and autocorrelation.
Units: line spacing D = 1, so the predicted return time is T = 2 pi.
"""
import csv, os
import numpy as np

T = 2*np.pi
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


def simulate(gamma=0.0, eta=1.0, N=81, sigma=0.12, periods=3.4, jitter=0.0, dt=0.0025, seed=1):
    """Input-output model: a_n' = -(i n + gamma) a_n - g/2 S + g b_in,  b_out = b_in - S,
    S = g sum(a_n).  g^2 = 2 eta/pi gives a one-way absorber when eta = 1.
    RK4 in time. gamma is the decay rate of each line's coherence."""
    n = np.arange(-(N//2), N//2 + 1).astype(float)
    if jitter:
        n = n + jitter*np.random.default_rng(seed).standard_normal(n.size)
    g = np.sqrt(2*eta/np.pi)
    f = lambda t: np.exp(-0.5*((t - 1.0)/sigma)**2)
    a = np.zeros(n.size, complex)
    rot = lambda a, t: -(1j*n + gamma)*a - 0.5*g*g*a.sum() + g*f(t)
    ts = np.arange(0, periods*T, dt); out = np.empty(ts.size, complex)
    for i, t in enumerate(ts):
        out[i] = f(t) - g*a.sum()
        k1 = rot(a, t); k2 = rot(a + dt/2*k1, t + dt/2)
        k3 = rot(a + dt/2*k2, t + dt/2); k4 = rot(a + dt*k3, t + dt)
        a = a + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    return ts, f(ts), out


def pulses(ts, inp, out, kmax=3):
    """Amplitude returned at delay kT, by projection on the input pulse."""
    dt = ts[1] - ts[0]; E = (inp**2).sum()*dt
    f = lambda t: np.interp(t, ts, inp, left=0, right=0)
    return [complex((f(ts - k*T)*out).sum()*dt/E) for k in range(kmax)]


def outer_coeffs(A, n=8):
    """Taylor coefficients of the minimum-phase r with |r|^2 = 1 - A on the circle."""
    c = np.fft.ifft(0.5*np.log(1 - A)); m = c.size
    h = np.zeros(m, complex); h[0] = c[0]; h[1:m//2] = 2*c[1:m//2]
    return np.fft.ifft(np.exp(np.fft.fft(h)))[:n].real


def main():
    rows, rep = [], {}
    # 1. critically coupled comb, several widths
    for gam in (0.0, 0.05, 0.1, 0.2, 0.4):
        p = pulses(*simulate(gamma=gam)); want = np.exp(-gam*T)
        rows.append(["matched", gam, abs(p[0]), abs(p[1]), want, abs(p[2])])
    # mismatched comb: r = (r0 - z)/(1 - r0 z), z = exp(i omega T)
    for eta in (0.5, 2.0):
        r0 = (1 - eta)/(1 + eta); p = pulses(*simulate(eta=eta))
        rows.append([f"eta={eta}", 0.0, abs(p[0]), abs(p[1]), abs(1 - r0**2), abs(p[2])])
        rep[f"r0 eta={eta}"] = (p[0].real, r0)
    # worst coupling for a searcher: prompt and first return equally strong (golden ratio bound)
    for gam in (0.0, 0.1):
        rho = np.exp(-gam*T); x = (np.sqrt(1 + 4*rho**2) - 1)/(2*rho); p = pulses(*simulate(eta=(1 - x)/(1 + x), gamma=gam))
        rows.append(["weakest-case coupling", gam, abs(p[0]), abs(p[1]), x, abs(p[2])])
    # uneven lines wash the return out
    p = pulses(*simulate(jitter=0.25)); rows.append(["lines jittered by 0.25 of spacing", 0.0, abs(p[0]), abs(p[1]), float("nan"), abs(p[2])])
    # 2. same absorption, different delays
    th = np.linspace(0, 2*np.pi, 4096, endpoint=False)
    r = lambda k, w=0.3: np.exp(1j*k*th)*(np.exp(-w) - 0.999*np.exp(1j*th))/(1 - 0.999*np.exp(-w)*np.exp(1j*th))
    A = 1 - abs(r(0))**2
    rep["absorption identical"] = max(abs(1 - abs(r(k))**2 - A).max() for k in (1, 5, 50))
    first = {}
    for k in (0, 1, 5, 50):
        c = np.fft.fft(r(k))/th.size   # coefficient of exp(i n th)
        first[k] = int(np.argmax(abs(c) > 1e-6))
    rep["first return (units of T) for inner factor z^k"] = first
    # 3. identities, and the largest possible prompt return
    c = np.fft.fft(r(5)).real/th.size
    rep["energy: sum r_n^2, 1-mean(A)"] = ((c**2).sum(), 1 - A.mean())
    Ak = np.fft.fft(A).real/th.size
    rep["autocorrelation lag 1, -A_1"] = ((c[1:]*c[:-1]).sum(), -Ak[1])
    o = outer_coeffs(np.clip(A, 0, 1 - 1e-12)); rep["Jensen bound, outer r_0"] = (np.exp(0.5*np.log(1 - A).mean()), abs(o[0]))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "comb_time_domain.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "decay_rate_over_spacing", "prompt", "at_T", "predicted_at_T", "at_2T"])
        for x in rows: w.writerow([x[0], x[1]] + [f"{v:.4f}" for v in x[2:]])
    return rows, rep


if __name__ == "__main__":
    rows, rep = main()
    for x in rows: print(x)
    for k, v in rep.items(): print(k, v)
