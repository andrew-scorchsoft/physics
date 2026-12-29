"""Does a real recording medium lock two records? Numbers for MEDIUM.md. About a minute, one process.
Units: slots unless stated. h = Bob's clock offset minus Alice's. x = the hidden balanced sign."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools, sys
import numpy as np
from math import erf, sqrt, pi

FAIL = []
def check(name, ok, info=""):
    print(("ok    " if ok else "FAIL  ")+name, info)
    if not ok: FAIL.append(name)
rng = np.random.default_rng(261)
cost = lambda m: 1-(1-(2-sqrt(2))/m)**2              # R413 named-slot error of a perfect test on m equal slots
halves = lambda M: np.r_[np.ones(M//2), -np.ones(M-M//2)]

# ---------- 1. one secret relative shift is enough (branch inequality in the one-shift lemma) ----------
def one_shift():
    print("\n[1] one uniform relative shift, signal in Alice's lab, S and A handled jointly")
    worst = 1e9
    for _ in range(4000):
        M = int(rng.integers(2, 7));
        c = rng.normal(size=M)+1j*rng.normal(size=M); c /= np.linalg.norm(c)
        k = 3; mix = rng.random()**3
        # C_i = K(|sigma_i>|a_i>): any vectors in (rest) x (audit register of A); biased to the right label
        C = (rng.normal(size=(M, k, M))+1j*rng.normal(size=(M, k, M)))*mix
        B = (rng.normal(size=(M, k, M))+1j*rng.normal(size=(M, k, M)))*mix*rng.random()
        for i in range(M):
            C[i, :, i] += rng.normal(size=k); B[i, :, i] += rng.normal(size=k)
        if rng.random() < .5: C, B = np.abs(C), np.abs(B)*np.where(np.arange(M)[:, None, None] == np.arange(M), 1, -1)
        gam = (abs(c)**2*(abs(C)**2).sum((1, 2))).sum(); bet = (abs(B)**2).sum((1, 2)).mean()
        dAe = 1-sum(abs(c[i])**2*(abs(C[i, :, i])**2).sum() for i in range(M))/gam
        dBe = 1-sum((abs(B[l, :, l])**2).sum() for l in range(M))/M/bet
        X = np.mean([np.linalg.norm(np.einsum('i,iab,icd->abcd', c, C, B[(np.arange(M)+h) % M]))**2 for h in range(M)])
        cc, ss = sqrt((1-dAe)*(1-dBe)), sqrt(max(dAe*dBe, 0))
        worst = min(worst, X/(gam*bet)-max(cc-ss, 0)**2)
    check("X >= w (c-s)_+^2 on 4000 random branches, M=2..6", worst > -1e-10, f"smallest margin {worst:.2e}")

def ppt(M, W, z, cyclic=False, G=1.):
    """Least delta_A+delta_B over PPT instruments on (S and A together) | B, h uniform on W values."""
    import cvxpy as cp
    N = M if cyclic else M+W-1
    D = M*N; Z = np.kron(np.diag(z), np.eye(N))
    E = {(a, d): cp.Variable((D, D), PSD=True) for a in range(M) for d in range(W)}
    def T(X):                                        # partial transpose on B
        return cp.bmat([[X[i*N:(i+1)*N, j*N:(j+1)*N].T for j in range(M)] for i in range(M)])
    tot = sum(E.values())
    con = [tot+Z@tot@Z == np.eye(D)]+[T(X) >> 0 for X in E.values()]
    g = 0; ok = 0
    for h in range(W):
        p = np.zeros(D); q = np.zeros(D)
        for i in range(M):
            v = i*N+(i+h) % N; p[v] = 1/sqrt(M); q[v] = z[i]/sqrt(M)
            for (a, d), X in E.items():
                ok = ok+2*X[v, v]*((a == i)+((a+d) % N == (i+h) % N))/(M*W)
        g = g+(cp.trace(np.outer(p, p)@tot)-cp.trace(np.outer(q, q)@tot))/W
    pr = cp.Problem(cp.Minimize(2-ok), con+[g >= G])
    pr.solve(solver=cp.SCS, eps=1e-4, max_iters=8000)
    return pr.value, pr.status

def sdp():
    print("\n[2] PPT limits: least mean error (delta_A+delta_B)/2 of a perfect test, S and A held together")
    v, s = ppt(2, 2, halves(2), cyclic=True, G=.51)
    check("M=2, uniform cyclic h: G=0.51 costs delta=0.15 (one-shift lemma, 4d(1-d)=0.51)", abs(v/2-.15) < 2e-3, f"{v/2:.4f}")
    for W in (1, 2, 3):
        v, s = ppt(4, W, halves(4))
        print(f"   M=4, h uniform on {W} values: PPT floor {v/2:.3f}   best protocol here {best(4, np.ones(W)/W)[0]:.3f}  ({s})")

# ---------- 3. the vernier protocol, exact state ----------
def vernier(M, b):
    """g,h uniform on 0..b-1. All three announce slot mod b, so g and h become known. Then S and B read their
    residue class in the Fourier basis, A makes R413's gentle test and announces k, B writes k+h-g."""
    m = M//b; z = halves(M); N = M+b
    F = np.exp(-2j*pi*np.outer(np.arange(m), np.arange(m))/m)/sqrt(m)
    G = 0; eA = eB = 0
    for g, h in itertools.product(range(b), repeat=2):
        for x in (0, 1):
            psi = np.zeros((M, N, N), complex)
            for i in range(M): psi[i, i+g, i+h] = (z[i] if x else 1)/sqrt(M)
            for r in range(b):                       # residue of S; A and B then hold r+g, r+h mod b
                idx = r+b*np.arange(m)
                t = psi[np.ix_(idx, idx+g, idx+h)]
                t = np.einsum('ks,lb,sab->kla', F, F, t)
                w = np.exp(2j*pi*np.add.outer(np.add.outer(np.arange(m), np.arange(m)), np.zeros(m))*np.arange(m)/m)
                t = t*w                              # A undoes the two reported phases
                zc = z[idx]
                P1 = np.outer(zc, zc)/m; P0 = np.ones((m, m))/m
                K1 = P1+(np.eye(m)-P0-P1)/sqrt(2)
                G += (1 if x else -1)*np.linalg.norm(t@K1.T)**2/b**2
        for i in range(M):                           # named runs
            r = i % b; j = i//b; zc = z[r+b*np.arange(m)]
            P1 = np.outer(zc, zc)/m; P0 = np.ones((m, m))/m; Q = (np.eye(m)-P0-P1)/sqrt(2)
            # Fourier phases reported on a named run are random and only multiply A's state by a phase
            ph = np.exp(2j*pi*np.arange(m)*rng.integers(m)/m)
            surv = sum(abs((K@(ph*np.eye(m)[j]))[j])**2 for K in (P0+Q, P1+Q))
            eA += (1-surv)/(M*b*b)
    return G, eA                                     # Bob's rebuilt value is wrong exactly when Alice's is

def best(M, q, moduli=None):
    """Least mean error of a perfect test found: announce slot mod b, guess h, tester and copier drawn at random."""
    out = (0.5, 0)
    for b in (moduli or [b for b in range(1, M//2+1) if M % b == 0 and (M//b) % 2 == 0]):
        c = cost(M//b)
        p = sum(q[r::b].max() for r in range(min(b, len(q))))
        out = min(out, (.5*(c+1-(1-c)*p), b))
    return out
def gauss(s):
    k = np.arange(-int(8*s)-3, int(8*s)+4); q = np.exp(-k**2/(2*s*s)); return q/q.sum()
def floor_uniform(M, W):
    """PROVED floor on (dA+dB)/2 at G=1 for h uniform on W consecutive values."""
    t = (M-1)/(W+M-1)
    return max(0, (1-sqrt(2*t)-2*t)/(1-t))/2 if t < .5 else 0
def floor_gauss(M, s):
    k = np.arange(int(8*s)+4); q = np.exp(-k**2/(2*s*s)); q /= q[0]+2*q[1:].sum()
    w = (2*k[:-1]+1)*(q[:-1]-q[1:])                  # symmetric unimodal law = mixture of centred uniforms
    return sum(wi*floor_uniform(M, 2*i+1) for i, wi in zip(k, w)), w.sum()

def vern():
    print("\n[3] vernier: reading the slot modulo b finds the offset and spares the test")
    for M, b in ((8, 2), (12, 3), (12, 2), (24, 3)):
        G, e = vernier(M, b)
        check(f"M={M}, offsets unknown over {b} slots", abs(G-1) < 1e-9 and abs(e-cost(M//b)) < 1e-9, f"G={G:.6f}, both errors {e:.4f} (formula {cost(M//b):.4f})")
    print("   clock spread sigma/(M slots) -> mean record error of a perfect test, M=1024, slow sign")
    print("     sigma/M   best protocol (b)    proved floor")
    M = 1024
    for r in (.001, .003, .01, .03, .1, .2, .3, .5, 1, 3, 10, 30, 100, 1000):
        s = r*M; d, b = best(M, gauss(s)); f, one = floor_gauss(M, s); assert abs(one-1) < 1e-9
        print(f"     {r:7.3f}   {d:.4f} ({b:4d})        {f:.4f}")
    print("   same total spread in slots, sigma=5, longer packets:", [(M, round(best(M, gauss(5))[0], 4)) for M in (8, 32, 128, 1024, 8192)])

def fixed_offset():
    print("\n[4] an offset that stays put: moduli 3,5,7 on three runs, no run given up")
    M = 420; W = 105; res = {}
    for h in range(W): res.setdefault((h % 3, h % 5, h % 7), []).append(h)
    check("h recovered for every one of 105 offsets", all(len(v) == 1 for v in res.values()))
    print("   cost of a perfect test on those runs, M=420:", {b: round(cost(M//b), 4) for b in (3, 5, 7)}, " later runs:", round(cost(M), 4))

# ---------- 5. clocks as quantum hands ----------
def hands():
    print("\n[5a] F20's chain head as the clock hand: spin L/2 turned by omega t, start time unknown")
    from scipy.stats import binom
    # overlap of hands one slot apart: |cos(omega tau/2)|^L; uniform start over a full turn = exact cyclic shift
    for M in (2, 12, 64):
        N = 2*M                                       # slots per turn
        for err in (1/64,):
            L = 1
            def e(L):                                 # covariant (square-root) read-out of N equally spaced hands
                k = np.arange(L+1); lam = np.bincount(k % N, weights=binom.pmf(k, L, .5), minlength=N)
                return 1-(np.sqrt(lam).sum())**2/N
            while e(L) > err: L = int(np.ceil(L*1.02))+1
            print(f"   M={M}, {N} slots a turn: about L={L} sites for hand error 1/64; E spread sigma_E tau/hbar = {sqrt(L)/2*2*pi/N:.2f}")
    print("[5b] free Gaussian hand: hand error e against sigma_E tau/hbar (nearest-slot reading, sigma_t=hbar/2sigma_E)")
    for x in (.5, 1, 2, 2.42, 3): print(f"   sigma_E tau/hbar={x:4.2f}: e={1-erf(x/sqrt(2)):.4f}")
    # energy statistics carry no origin: exact finite check
    N = 24; a = np.exp(-((np.arange(N)-N/2+.5)/3.)**2/2); a /= np.linalg.norm(a)
    pE = [abs(np.fft.fft(np.roll(a, g)))**2/N for g in range(N)]
    check("energy distribution of a hand is the same for all origins", np.ptp(pE, axis=0).max() < 1e-12)
    # independent twirls: law of h is exactly uniform; common twirl: h unchanged
    q = np.zeros(N); np.add.at(q, (np.arange(N)[:, None]-np.arange(N)) % N, 1/N**2)
    check("separately prepared clocks, no reference: h exactly uniform on the period", np.ptp(q) < 1e-12)

# ---------- 6. energy superselection for the signal ----------
def spectra():
    print("\n[6] total-variation gap of the two energy spectra (signal alone, NO time reference at all)")
    n = 1 << 16; th = (np.arange(n)+.5)*2*pi/n
    for M in (2, 4, 12, 64):
        out = []
        for z in (halves(M), (-1.)**np.arange(M)):
            f = [abs(np.exp(1j*np.outer(th, np.arange(M)))@v)**2/M for v in (np.ones(M), z)]
            assert abs(f[0].mean()-1) < 1e-9
            out.append(.5*abs(f[0]-f[1]).mean())
        print(f"   M={M:3d}: halves {out[0]:.4f}   alternating {out[1]:.4f}")
        if M == 2: check("M=2 gives 2/pi", abs(out[0]-2/pi) < 1e-6)
    # three energy readings, all offsets unknown: sum of wavenumbers shows the sign
    M = 6; F = np.exp(-2j*pi*np.outer(np.arange(M), np.arange(M))/M)/sqrt(M); z = (-1.)**np.arange(M); P = []
    for v in (np.ones(M), z):
        tot = np.zeros(M)
        for g, h in itertools.product(range(M), repeat=2):
            psi = np.zeros((M,)*3, complex)
            for i in range(M): psi[i, (i+g) % M, (i+h) % M] = v[i]/sqrt(M)
            p = abs(np.einsum('ai,bj,ck,ijk->abc', F, F, F, psi))**2
            for a, b, c in itertools.product(range(M), repeat=3): tot[(a+b+c) % M] += p[a, b, c]/M**2
        P.append(tot)
    check("all shifts secret, three separate energy readings: G=1 (labels destroyed)", abs(.5*abs(P[0]-P[1]).sum()-1) < 1e-9)

# ---------- 7. drift ----------
C = 299792458.; g0 = 9.80665
def clocks():
    """rms time error in s after T seconds free running, one clock: (random part T*sigma_y(T), constant-rate part).
    TCXO, OCXO: Lombardi, NIST 1498 Table 17.5 and 2496 Table 42.2 (OCXO 1e-12 to 100 s, 1e-10 at a day, power law between).
    Cs: 5071A data sheet, 8.5e-14 at 1e4 s as white noise, floor 1e-14. Sr: 1902.02741 and 2403.10664. Upper-end values."""
    return {
        "TCXO quartz":            (lambda T: 1e-9*T,                          1e-6),
        "OCXO quartz":            (lambda T: 1e-12*T*max(1, T/100)**.681,       1e-8),
        "Cs beam (5071A opt 001)": (lambda T: max(8.5e-12*sqrt(T), 1e-14*T),  5e-13),
        "Sr lattice":             (lambda T: 4.8e-17*sqrt(T),         8.1e-19)}
def fmt(T):
    if T > 3.156e10: return ">1000 yr"
    for u, s in (("yr", 3.156e7), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1), ("ms", 1e-3), ("us", 1e-6), ("ns", 1e-9)):
        if T >= s: return f"{T/s:.3g} {u}"
    return f"{T:.1e} s"
def solve(f, target):
    lo, hi = 1e-15, 1e22
    if f(hi) < target: return float('inf')
    for _ in range(200):
        mid = sqrt(lo*hi); lo, hi = (mid, hi) if f(mid) < target else (lo, mid)
    return hi
def prediction():
    print("\n[8] sign gap at a fixed record error: offset known against offset secret and uniform")
    for M in (2, 4, 12, 64):
        for d in (.05, cost(12)):
            a = min(1, max(0, 1-(1-sqrt(1-d))*M/2)); a = max(a, 1/sqrt(2))     # cos(chi/2)
            print(f"   M={M:3d}, error {d:.4f}: known {2*a*sqrt(1-a*a):.3f}   secret at most {4*d*(1-d):.3f}")
    print("   optical phase slope: rate error turning an alternating sign into none, 1550 nm, 1 ns slots:", f"{1/(2*(C/1.55e-6)*1e-9):.1e}")
def drift():
    print("\n[7] free-running time after which the RELATIVE offset (two equal clocks) spreads by one packet span M tau")
    print("    A: rates uncalibrated.  B: rates calibrated, random noise only.  C: also compared again at reunion, equal wait, noise only")
    spans = [("2 x 100 ps", 2e-10), ("2 x 1 ns", 2e-9), ("12 x 1 ns", 1.2e-8), ("64 x 1 ns", 6.4e-8), ("12 x 1.65 us", 1.98e-5)]
    for n, (w, y) in clocks().items():
        for lab, sp in spans:
            A = solve(lambda T: sqrt(2)*sqrt(w(T)**2+(y*T)**2), sp); B = solve(lambda T: sqrt(2)*w(T), sp)
            # Brownian bridge for the white-frequency part, waits T and T: variance is half of one side's
            CC = fmt(solve(lambda T: w(T), sp)) if n[0] in "CS" else "n/a"
            print(f"   {n:24s} {lab:13s} A {fmt(A):>9s}   B {fmt(B):>9s}   C {CC:>9s}")
    print("    gravity alone, unknown height difference:")
    for dh in (.01, 1., 100., 1e4):
        y = g0*dh/C**2
        print(f"   dh={dh:7g} m: rate {y:.2e};  span 2 ns after {fmt(2e-9/y)},  20 us after {fmt(2e-5/y)}")
    print("    distance: 1 m of unknown path =", f"{1/C*1e9:.2f} ns")
    for n, T in (("Eu memory 20 ms", .02),):
        for c, (w, y) in clocks().items(): print(f"    {n}: {c:24s} uncalibrated relative drift {sqrt(2)*sqrt(w(T)**2+(y*T)**2):.1e} s, against 2 bins of 1.65 us")

if __name__ == "__main__":
    one_shift(); vern(); fixed_offset(); hands(); spectra(); drift(); prediction()
    if "--no-sdp" not in sys.argv: sdp()
    print("\nfailures:", FAIL or "none")
