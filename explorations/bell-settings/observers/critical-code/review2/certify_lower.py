"""Second referee: rigorous lower bound on the limiting CHSH value E_k S_k for one square wave per axis.

Written independently of check_critical.py and check_critical_bounds.py (nothing imported).
Needs numpy and mpmath only. One core. Default run (c = 0.288, period 42): about one to two minutes.

    python certify_lower.py                 # c = 0.288, coarse sector set, prints a certified lower bound
    python certify_lower.py 0.288 fine      # finer sector set (about four minutes), larger margin
    python certify_lower.py 0.289 extra     # finest set used in the report (about 12 minutes)

Units: Alice's noise variance 1, [X,Z] = -ik, k ~ N(0, 1/(4c^4)). Rule f = g = square wave of period L,
+1 on |x| < L/4 (mod L), -1 elsewhere.

Mathematics used (each checked in REVIEW-CRITICAL-2.md):
 (i)  S_k(v) >= S_{k+d}(v + d/2) for k, d >= 0 (vacuum ancilla with opposite commutator), and S_k(v)
      is nonincreasing in v. So on (k_{i-1}, k_i], S_k(1) >= S_{k_i}(1 + (k_i - k_{i-1})/2).
 (ii) At k = p L^2/(2 pi q), gcd(p,q) = 1, tau_k is the average over a torus of fibres of (1/q) tr.
      Averaging the fibres over one cell inside the trace norm (convexity) gives
      S_k(v) >= (2/q) tr|M|,  M = diag(fbar[(p j) mod q]) + circulant(fbar),
      where fbar_j is the mean of f_v over a cell of width L/q centred at j L/q. The factor 2 uses
      tau|F-G| = tau|F+G| (half-period shift of g).
 (iii) S_k >= 0 for |k| beyond the last sector.

Rigour of the arithmetic. Cell means are computed with mpmath at 30 digits from the closed form
mean of Phi = difference of psi(t) = t Phi(t) + phi(t); terms with |t| > 12 are replaced by their limits,
with the error bound phi(12)/144 per term added. Then everything is float64 with explicit a posteriori
bounds: tr|M| >= tr(M W)/||W||_2 for W = sign(M) from numpy.linalg.eigh; the floating error of tr(M W)
is bounded with gamma_n = n u/(1 - n u), and ||W||_2^2 <= 1 + ||W^T W - I||_F with the matmul error
bounded by gamma_q ||W||_F^2. Gaussian weights use mpmath erf at 30 digits.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, time, math
from math import gcd
import numpy as np
import mpmath as mp

mp.mp.dps = 30
U = 2.0 ** -53
gam = lambda n: n * U / (1 - n * U)
TCUT = 12
TAIL = float(mp.npdf(TCUT) / TCUT ** 2) * 1.01      # bound on |psi(t) - max(t,0)| for |t| >= 12


def psi(t):
    """psi(t) = t Phi(t) + phi(t), the antiderivative of Phi; replaced by max(t,0) beyond |t| = 12"""
    if t > TCUT:
        return t, TAIL
    if t < -TCUT:
        return mp.mpf(0), TAIL
    return t * mp.ncdf(t) + mp.npdf(t), mp.mpf(0)


def cell_means(q, L, v):
    """float64 means of f_v over cells [jL/q - h/2, jL/q + h/2], and a bound on their total error"""
    sig = mp.sqrt(mp.mpf(v)); Lm = mp.mpf(L); h = Lm / q
    vals, err = [], 0.0
    for j in range(q // 2 + 1):                     # f_v is even, so f_{q-j} = f_j
        x = Lm * j / q; tot = mp.mpf(0); e = 0.0
        for m in (-1, 0, 1):                        # farther images: distance > 5L/4 - h, contribute < 1e-150, covered by the 1e-25 padding
            for a, sg in ((Lm / 4, 1), (-Lm / 4, -1)):
                cc = x + a - m * Lm
                p1, e1 = psi((cc + h / 2) / sig); p2, e2 = psi((cc - h / 2) / sig)
                tot += sg * (p1 - p2); e += float(e1 + e2)
        val = -1 + 2 * sig * tot / h
        vals.append(float(val)); err = max(err, float(2 * sig / h) * e + 1e-25)
    f = np.array([vals[min(j, q - j)] for j in range(q)])
    return f, err + 2.3e-16                         # rounding to float64 (|f| <= 1)


_cos = {}
def cos_table(q):
    if q not in _cos:
        _cos[q] = np.array([float(mp.cos(2 * mp.pi * r / q)) for r in range(q)])
    return _cos[q], 2.3e-16


def sector_lower_bound(L, p, q, v):
    """rigorous lower bound on S_k(noise v) at k = p L^2/(2 pi q); returns (bound, plain float estimate)"""
    f, ef = cell_means(q, L, v)
    ct, ec = cos_table(q); j = np.arange(q)
    c = (ct[np.outer(j, j) % q] @ f) / q            # first column of the circulant (eigenvalues f)
    ecm = ef + ec + gam(q + 3) * np.abs(f).max()
    M = c[(j[:, None] - j[None, :]) % q]
    M[j, j] += f[(p * j) % q]
    eM = ecm + ef + 8 * U
    lam, V = np.linalg.eigh(M)
    W = (V * np.sign(lam)) @ V.T; W = (W + W.T) / 2
    prod = M * W
    trMW = prod.sum() - gam(q * q + 3) * np.abs(prod).sum() * 1.01 - eM * np.abs(W).sum() * 1.01
    P = W.T @ W; P[j, j] -= 1
    beta2 = 1 + math.sqrt((P * P).sum()) * 1.01 + gam(q + 3) * (W * W).sum() * 1.01
    est = 2 * np.abs(lam).sum() / q
    if trMW <= 0:
        return 0.0, est
    return 2 * trMW / math.sqrt(beta2) / q * (1 - 1e-13), est


def certify(c_str="0.288", L=42, Q1=200, Q2=400, Qbig=1500, d0=0.01, kswitch=12.0, verbose=True):
    c = mp.mpf(c_str); s = 1 / (2 * c * c); uA = mp.mpf(L) ** 2 / (2 * mp.pi); u = float(uA)
    kmax = 6.5 * float(s)
    cand = {}
    for q in range(Q1, Q2 + 1):
        for p in range(1, int(kmax / u * q) + 2):
            if gcd(p, q) == 1:
                cand.setdefault(p / q, (p, q))
    for q in range(Q2 + 1, Qbig + 1):
        cand.setdefault(1 / q, (1, q))
    keys = np.array(sorted(cand)); ks = keys * u
    sel, k = [], 0.0
    while k < kmax:                                  # next sector: first rational point beyond k + delta(k)
        i = np.searchsorted(ks, k + d0 * (1 + max(0.0, k - kswitch) / 4) - 1e-12)
        if i >= len(ks):
            break
        sel.append(cand[keys[i]]); k = ks[i]
    t0 = time.time(); total = mp.mpf(0); kprev = mp.mpf(0); eprev = mp.mpf(0); est = mp.mpf(0)
    for n, (p, q) in enumerate(sel):
        kA = uA * p / q
        v = math.nextafter(float(1 + (kA - kprev) / 2) * (1 + 1e-15), 2.0)   # v >= exact value
        lb, e_ = sector_lower_bound(L, p, q, v)
        e = mp.erf(kA / (s * mp.sqrt(2))); P = e - eprev
        total += P * lb; est += P * e_
        kprev, eprev = kA, e
        if verbose and n % 300 == 0:
            print(f"  sector {n}/{len(sel)}: k = {float(kA):.3f}, q = {q}, bound so far {float(total):.6f}, {time.time() - t0:.0f} s", flush=True)
    return total, len(sel), 1 - eprev


if __name__ == "__main__":
    cs = sys.argv[1] if len(sys.argv) > 1 else "0.288"
    mode = sys.argv[2] if len(sys.argv) > 2 else "quick"
    T0 = time.time()
    if mode == "extra":
        tot, n, rest = certify(cs, 42, 400, 800, 3000, 0.003)
    elif mode == "fine":
        tot, n, rest = certify(cs, 42, 250, 500, 3000, 0.006)
    else:
        tot, n, rest = certify(cs, 42)
    print(f"c = {cs}, period 42, {n} sectors: certified E_k S_k >= {mp.nstr(tot - mp.mpf('1e-25'), 12)}"
          f"  (mass beyond last sector, bounded below by 0: {mp.nstr(rest, 3)})")
    print("violation certified" if tot > 2 else "NOT certified", f"; time {time.time() - T0:.0f} s")
