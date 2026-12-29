"""Checks for NATURAL-LOCKS.md: records labelled by energy or charge, keepers without a shared clock.

Run: OPENBLAS_NUM_THREADS=1 python natural_locks.py      (one process, well under a minute)

State on one run: sum_i sqrt(q_i) z_i^x exp(i phi_i) |i>_A |i>_B.  phi is the unknown clock phase.
All gaps G are for the best message protocol; the note proves that equals the joint optimum here.
"""
import itertools
import math
from collections import defaultdict
import numpy as np

rng = np.random.default_rng(29122026)
PI = math.pi


def trace_gap(a, b):
    return 0.5 * np.abs(np.linalg.eigvalsh(a - b)).sum()


# ---------------------------------------------------------------- 1. one run, phase partly known
def gap_partial(z, s, q=None, levels=None):
    """Gaussian clock error; s = spacing * sigma / hbar."""
    M = len(z)
    q = np.full(M, 1 / M) if q is None else q
    e = np.arange(M) if levels is None else np.asarray(levels, float)
    K = np.exp(-0.5 * (s * (e[:, None] - e[None])) ** 2)
    r = np.sqrt(np.outer(q, q)) * K
    return trace_gap(r, r * np.outer(z, z))


def halves(M):
    return np.r_[np.ones(M // 2), -np.ones(M - M // 2)]


def alternating(M):
    return (-1.0) ** np.arange(M)


print("1. One run. Clock error s = (level spacing) * sigma / hbar. Best gap by messages")
svals = [0.01, 0.03, 0.1, 0.3, 1, 2, 3]
print("   s                 " + "".join(f"{s:8g}" for s in svals))
for name, z in [("M=2", alternating(2)), ("M=8 alternating", alternating(8)), ("M=8 halves", halves(8)),
                ("M=64 alternating", alternating(64)), ("M=64 halves", halves(64)),
                ("M=512 halves", halves(512))]:
    g = [gap_partial(z, s) for s in svals]
    M = len(z)
    for s, x in zip(svals, g):
        lower = 1 - s * s * (M * M - 1) / 6
        upper = 2 * sum(math.exp(-0.5 * (s * k) ** 2) for k in range(1, 4000))
        assert lower - 1e-9 <= x <= min(1, upper) + 1e-9
    print(f"   {name:18s}" + "".join(f"{x:8.3f}" for x in g))
assert abs(gap_partial(alternating(2), 0.7) - math.exp(-0.245)) < 1e-12
print("   bounds 1-s^2(M^2-1)/6 <= G <= 2 sum_k exp(-s^2k^2/2) hold in every case; M=2 is exp(-s^2/2)")
print("   M=512 halves, G against M*s:", [(c, round(float(gap_partial(halves(512), c / 512)), 3)) for c in (0.5, 1, 2, 4, 8, 16)])


# ---------------------------------------------------------------- 1b. messages reach the joint optimum
def check_messages(M=5):
    """Bob reads in the Fourier basis and sends k; Alice undoes the phase. She then holds the same matrix alone."""
    r = np.zeros((M, M), complex)
    v = rng.normal(size=(M, 3)) + 1j * rng.normal(size=(M, 3))
    r = v @ v.conj().T
    r /= np.trace(r)
    big = np.zeros((M * M, M * M), complex)
    for i in range(M):
        for j in range(M):
            big[i * M + i, j * M + j] = r[i, j]
    w = np.exp(2j * PI / M)
    for k in range(M):
        f = np.array([w ** (k * j) for j in range(M)]) / math.sqrt(M)
        B = np.kron(np.eye(M), f.conj()[None])
        out = B @ big @ B.conj().T
        D = np.diag([w ** (k * i) for i in range(M)])
        out = D @ out @ D.conj().T
        assert np.allclose(out, r / M)


check_messages()
print("   message protocol turns the two-party state into the same matrix held by one party: checked, M=5")


# ---------------------------------------------------------------- 2. n runs with the phase fixed, z the same on all
def gap_runs(z, n, levels=None, q=None):
    """Exact: G_n = sum over total label of sqrt(P^2-|O|^2). Integer levels, phase uniform over a period."""
    M = len(z)
    q = np.full(M, 1 / M) if q is None else q
    e = list(range(M)) if levels is None else levels
    p = np.zeros(max(e) + 1)
    o = np.zeros(max(e) + 1, complex)
    for i in range(M):
        p[e[i]] += q[i]
        o[e[i]] += q[i] * z[i]
    P, O = np.array([1.0]), np.array([1.0 + 0j])
    for _ in range(n):
        P, O = np.convolve(P, p), np.convolve(O, o)
    return float(np.sqrt(np.clip(P**2 - np.abs(O) ** 2, 0, None)).sum())


def gap_runs_brute(z, n):
    M = len(z)
    seqs = np.array(list(itertools.product(range(M), repeat=n)))
    tot = seqs.sum(1)
    amp = np.prod(np.asarray(z)[seqs], axis=1)
    r = (tot[:, None] == tot[None]) / M**n
    return trace_gap(r.astype(float), r * np.outer(amp, amp))


print("\n2. Same unknown phase on n runs, equally spaced levels, influence present on all runs or on none")
for z in (halves(4), alternating(4), np.array([1, 1, -1.0]), np.array([1, -1, -1, 1.0])):
    for n in (1, 2, 3, 4):
        assert abs(gap_runs(z, n) - gap_runs_brute(z, n)) < 1e-9
print("   exact formula agrees with full matrices for M=3,4 and n=1..4")
print("   runs n              " + "".join(f"{n:7d}" for n in (1, 2, 3, 4, 8, 16, 32)))
for name, z in [("M=4 alternating", alternating(4)), ("M=4 halves", halves(4)), ("M=3 (+,+,-)", [1, 1, -1]),
                ("M=8 halves", halves(8)), ("M=64 halves", halves(64)), ("M=64, one flipped", np.r_[np.ones(20), -1, np.ones(43)])]:
    print(f"   {name:20s}" + "".join(f"{gap_runs(np.array(z, float), n):7.3f}" for n in (1, 2, 3, 4, 8, 16, 32)))

print("   sign patterns with first entry + that stay hidden, all patterns tried (levels 0..M-1):")
for M in range(2, 9):
    hid = []
    seen2 = 0
    for tail in itertools.product((1, -1), repeat=M - 1):
        z = np.array((1,) + tail, float)
        if max(gap_runs(z, n) for n in (1, 2, 3, 4)) < 1e-6:
            hid.append("".join("+" if a > 0 else "-" for a in z))
        elif gap_runs(z, 2) > 1e-6:
            seen2 += 1
    assert hid == ["+" * M, "".join("+-"[i % 2] for i in range(M))] and seen2 == 2 ** (M - 1) - 2
    print(f"     M={M}: hidden {hid}; every other pattern ({seen2}) already shows at two runs")


# ---------------------------------------------------------------- 3. general levels: relations between them
def first_run_seen(z, levels, nmax=5):
    for n in range(1, nmax + 1):
        if gap_runs(np.array(z, float), n, levels) > 1e-6:
            return n
    return None


print("\n3. Uneven integer levels: number of runs at which each sign pattern first shows (None = not by 5 runs)")
for levels in ([0, 1, 3], [0, 1, 4], [0, 1, 3, 4], [0, 1, 3, 7], [0, 2, 3, 7]):
    d = {}
    for tail in itertools.product((1, -1), repeat=len(levels) - 1):
        z = (1,) + tail
        d["".join("+" if a > 0 else "-" for a in z)] = first_run_seen(z, levels)
    print("  ", levels, d)
    parity = "".join("+-"[(e - levels[0]) % 2] for e in levels)
    assert {k for k, v in d.items() if v is None} == {"+" * len(levels), parity}
print("   the ones never seen are exactly 'all the same' and 'sign = parity of the level number'")


def gap_two_runs_uneven(a, s, z=(1, 1, -1)):
    """Levels 0,1,2+a, Gaussian clock error s, two runs with the same error."""
    e = np.array([0, 1, 2 + a])
    seqs = list(itertools.product(range(3), repeat=2))
    tot = np.array([e[i] + e[j] for i, j in seqs])
    amp = np.array([z[i] * z[j] for i, j in seqs], float)
    r = np.exp(-0.5 * (s * (tot[:, None] - tot[None])) ** 2) / 9
    return trace_gap(r, r * np.outer(amp, amp))


print("   levels 0,1,2+a, pattern (+,+,-), clock error s=5, two runs:",
      [(a, round(float(gap_two_runs_uneven(a, 5)), 3)) for a in (0, 0.05, 0.2, 0.5)])


# ---------------------------------------------------------------- 4. the setting changes between runs
def gap_switched(z, levels=None, same_phase=1.0):
    """Two runs: influence on the first only, against on neither. Phase uniform per level unless levels given."""
    M = len(z)
    seqs = np.array(list(itertools.product(range(M), repeat=2)))
    if levels is None:
        same = np.array([[sorted(a) == sorted(b) for b in seqs.tolist()] for a in seqs.tolist()])
    else:
        t = np.array(levels)[seqs].sum(1)
        same = t[:, None] == t[None]
    r = same / M**2
    amp = np.asarray(z, float)[seqs[:, 0]]
    return trace_gap(r, r * np.outer(amp, amp))


print("\n4. Influence switched on for one of two runs that share the phase")
for name, z in [("M=2", alternating(2)), ("M=4 alternating", alternating(4)), ("M=4 halves", halves(4))]:
    print(f"   {name:16s} every level its own unknown phase: {gap_switched(z):.3f}; equally spaced: {gap_switched(z, range(len(z))):.3f}")
    assert abs(gap_switched(z) - 0.5) < 1e-9


def gap_reference(n):
    """M=2: n unread earlier runs with the influence known to be off, then one run to be tested."""
    N = n + 1
    return sum(math.comb(N, k) * 2.0 ** (-N) * 2 * math.sqrt(k * (N - k)) / N for k in range(1, N))


print("   M=2, n unread earlier runs with the influence known to be off:",
      [(n, round(gap_reference(n), 3)) for n in (0, 1, 2, 5, 10, 50, 200)])

# ---------------------------------------------------------------- 5. laboratory numbers
C, G0 = 299792458.0, 9.80665
records = [  # name, frequency in Hz
    ("Sr-87 clock transition, 429 THz", 429228004229873.0),
    ("Photon number at 1550 nm", C / 1550e-9),
    ("Cs-133 hyperfine, 9.19 GHz", 9192631770.0),
    ("Rb-87 hyperfine, 6.83 GHz", 6834682610.904),
    ("Silicon phonon, 5.1 GHz", 5.1e9),
    ("Eu:YSO nuclear, 46.2 MHz", 46.18e6),
    ("Proton at 1 T, 42.6 MHz", 42.577478461e6),
    ("Sr-88+ Zeeman, 14 MHz", 14e6),
]
ROOT2 = math.sqrt(2)


def table_dev(points):
    x = np.log([p[0] for p in points])
    y = np.log([p[1] for p in points])
    return lambda T: math.exp(np.interp(math.log(T), x, y))


cs = table_dev([(1e-2, 7.5e-11), (1e-1, 1.2e-11), (1, 5e-12), (10, 3.5e-12), (100, 8.5e-13), (1e3, 2.7e-13), (1e4, 8.5e-14),
                (1e5, 2.7e-14), (4.32e5, 1e-14)])
hm = table_dev([(1, 1.5e-13), (10, 2e-14), (100, 5e-15), (1e3, 2e-15), (1e4, 1.5e-15)])
clocks = [  # name, constant rate error, noise as fractional frequency at averaging time T, shortest quoted T
    ("Quartz TCXO, free", 1e-6, lambda T: 1e-9, 0),
    ("Quartz TCXO, rate removed", 0, lambda T: 1e-9, 1),
    ("Caesium 5071A, free", 5e-13, cs, 1e-2),
    ("Hydrogen maser, rate removed", 0, hm, 1),
    ("Best cavity laser, rate removed", 0, lambda T: 5e-17, 1),
    ("Strontium lattice clock, free", 8.1e-19, lambda T: 4.8e-17 / math.sqrt(T), 1),
    ("Height unknown by 1 m", G0 / C**2 / ROOT2, lambda T: 0, 0),
    ("Height unknown by 1 cm", G0 * 0.01 / C**2 / ROOT2, lambda T: 0, 0),
]


def relock(tau, rate, noise):
    """Time for the rms offset between two such clocks to reach tau (rate and noise added in quadrature)."""
    f = lambda T: ROOT2 * T * math.hypot(rate, noise(T))
    lo, hi = 1e-12, 1e14
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if f(mid) < tau else (lo, mid)
    return lo


def human(T):
    for u, v in (("yr", 3.156e7), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1), ("ms", 1e-3), ("us", 1e-6), ("ns", 1e-9)):
        if T >= v:
            return f"{T / v:.2g} {u}"
    return f"{T:.1e} s"


print("\n5. Needed sync tau* = hbar/dE = 1/(2 pi nu), and time for two such clocks to drift apart by that much")
for name, nu in records:
    tau = 1 / (2 * PI * nu)
    print(f"   {name:34s} tau* = {tau:.3g} s   path equal to tau*: {tau * C:.3g} m")
    for cname, rate, noise, tmin in clocks:
        T = relock(tau, rate, noise)
        flag = "" if T >= tmin else "  (shorter than any quoted averaging time)"
        print(f"        {cname:34s} {human(T):>9s}{flag}")

print("\n   Residual gap exp(-(sigma/tau*)^2/2) after common methods (M=2):")
for m, sig in [("GPS common view, 1 ns", 1e-9), ("GPS common view, 10 ns", 1e-8), ("fibre timing, 50 ps", 5e-11), ("optical two-way, 1 fs", 1e-15)]:
    print(f"     {m:24s}" + "; ".join(f"{n.split(',')[0]} {math.exp(-0.5 * min(1e3, (sig * 2 * PI * nu) ** 2)):.3f}" for n, nu in records))

# fibre phase between runs
print("\n   Fibre phase drift 2.4 rad/ms at 100 km: 1 rad in", human(1e-3 / 2.4), "; at 0.48 successes per second the wait is", human(1 / 0.48))
print("   Laser check: two cavity lasers at 194 THz reach 1 rad in", human(relock(1 / (2 * PI * 194e12), 0, lambda T: 5e-17)),
      "(measured coherence time for these lasers: 11 s to 55 s)")
print("   Superconducting charge 2e: 1 nV unknown for 1 s turns the phase by", f"{2 * PI * 483597.8484e9 * 1e-9:.3g} rad")
