"""Reruns the main numbers in about a minute. Needs numpy, scipy and mpmath. No detector data, no network."""
import csv, os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(k, "1")   # processes, not threads
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import comb, kerr_ladder as K, ladder, hawking_check, zero_line, depth_map

bad = 0
def check(name, ok, note=""):
    global bad; bad += not ok; print("ok  " if ok else "FAIL", name, note)

if __name__ == "__main__":          # needed so that worker processes don't rerun this file
    # The groups don't depend on each other, so start them together. Every check below still runs.
    pool = ProcessPoolExecutor(2)
    F = {n: pool.submit(f) for n, f in (("comb", comb.main), ("ladder", ladder.main), ("rate", hawking_check.rate), ("depth", depth_map.main))}
    rows, r = K.main(); t = {x[0]: x for x in rows}
    check("spacing: first law matches the exact level formula", all(abs(K.spacing(a, K.CHI)/K.spacing_from_levels(a, K.CHI) - 1) < 1e-9 for _, a in K.ALPHAS))
    check("8 pi delay is 9.89 ms", abs(r["T8"] - 9.886) < 0.01, f"{r['T8']:.3f}")
    check("published window covers alpha 0.83 to 20.7", abs(r["a_lo"] - .828) < .01 and abs(r["a_hi"] - 20.70) < .02)

    d, q = F["depth"].result(); d = {x[0]: x for x in d}
    check("depth: a Planck-length surface has a round trip near the published 292 ms", abs(q["planck_round_trip"] - 292) < 1.5, f"{q['planck_round_trip']:.1f}")
    check("depth: at Planck depth no named step up to 8 pi is excluded", not any(d[n][-1] for n in ("4 ln 2", "4 ln 3", "8 ln 2", "4 pi", "8 pi")))
    check("depth: at Planck depth, exclusion starts near a step of 34", abs(q["step_excluded_at_planck_depth_above"] - 34.1) < .5)
    check("widths: 4 ln 2 is above the limit with 2007.13761 and below it with 1909.01254", d["4 ln 2"][3] > .077 and max(d["4 ln 2"][4:7]) < .059, f"{d['4 ln 2'][3]} and {d['4 ln 2'][4:7]}")
    check("widths: 4 ln 3 is above the limit with both, just", min(d["4 ln 3"][3:7]) > .077, f"{min(d['4 ln 3'][3:7])}")
    check("whole hole: Planck depth needs steps below 0.85 (0.42 with no zero line)", abs(q["whole_hole_planck_max_step"] - .849) < .01 and abs(q["whole_hole_planck_max_step_no_zero_line"] - .424) < .01)

    z, zr = zero_line.main(); zr = {(x[0], x[1]): x[2:] for x in zr}
    check("Theorem 4a: K(T-t) = -K(t)* on 120 random ladders", z["identity"] < 1e-10, f"{z['identity']:.1e}")
    check("Theorem 4c: totals back by T/2 are at least 1/3", min(z["bounded comb: total |return| by T/2, by T"][0], z["smallest found, 12 starts"][0]) > 1/3, f"smallest found {z['smallest found, 12 starts'][0]:.3f}")
    check("Theorem 4d: odd lines return nothing before T/2, then all of it", z["odd lines only: total |return| before T/2, just after"][0] < 1e-9 and abs(z["odd lines only: total |return| before T/2, just after"][1] - 1) < .01)
    check("1/2 bound, real r: G >= 1 - total on 3000 random returns", z["real r: least G - (1 - total), 3000 random"] > -1e-12)
    check("1/2 bound, complex r: search finds nothing below 1/2", z["complex r of total 1/2: least Re G"] > .5 - 1e-6)
    h = z["lines at (n+1/2)D: K at 0.1, 0.5, 0.9, 1.1 T"]
    check("half-step offset: ordinary all the way to T, so the loose claim is FALSE", max(abs(v - 1) for v in h[:3]) < 1e-3 and abs(h[3] + 1) < 1e-3)
    check("changing state: two kicks half a period apart can't both look ordinary", z["changing state: break of the two-kick identity"] < 1e-10)
    e = z["early return, 4 ln 2: energy share, peak height, height after T/10, frequency"]
    check("early return for 4 ln 2 is a faint tone near 184 Hz", .06 < e[0] < .09 and e[1] < .1 and abs(e[3] - 184) < 1, f"{e}")
    check("no zero line, 8 pi: matches the referee's 0.72 and 0.70", abs(zr["8 pi", "zero line absent"][0] - .72) < .01 and abs(zr["8 pi", "zero line absent"][1] - .70) < .01)
    check("zero line present: nothing before T", zr["8 pi", "zero line present"][0] < .005)
    check("escape: a slow pair with delta T = 0.3 restores the ordinary behaviour", zr["8 pi", "absent, slow pair at delta T = 0.3"][0] < .02)

    rows, rep = F["comb"].result()
    for x in rows:
        if np.isfinite(x[4]): check(f"time domain vs theorem: {x[0]}, decay {x[1]}", abs(x[3] - x[4]) < 0.025, f"{x[3]:.3f} vs {x[4]:.3f}")
    check("weakest case: prompt equals first return", abs([x for x in rows if x[0].startswith("weakest")][0][2] - 0.618) < 0.02)
    check("counterexample: same absorption, delays 0, 1, 5, 50", rep["absorption identical"] < 1e-12 and list(rep["first return (units of T) for inner factor z^k"].values()) == [0, 1, 5, 50])
    for k in ("energy: sum r_n^2, 1-mean(A)", "autocorrelation lag 1, -A_1", "Jensen bound, outer r_0"): check(k, abs(rep[k][0] - rep[k][1]) < 1e-9)

    L = F["ladder"].result()
    check("harmonic ladder: a strong drive changes nothing (an identity)", all(abs(x[4] - 1) < 1e-3 for x in L if x[0] == "harmonic"))
    check("random links: after 2 levels the return no longer matches the original", all(abs(x[4]) < 0.3 for x in L if x[0] != "harmonic" and x[2] > 1.5))
    h, p = F["rate"].result(); fit = K.alpha_crit(0)*K.kappa(0)/(8*np.pi); q = sum(h.values())/fit
    check("our zero-spin Hawking rate is 1.40 times the published fit", abs(q - 1.395) < .02, f"{q:.3f}")

    R = os.path.join(comb.OUT, "residual_8pi.csv"); left = [float(x["snr_left"]) for x in csv.DictReader(open(R))]
    check("stored: an SNR 50 return leaves at least 33 after refitting (published residual: 6.86)", min(left) > 33, f"{min(left)}")
    C = list(csv.DictReader(open(os.path.join(comb.OUT, "calibration.csv"))))
    check("stored: fake SNR 45 returns always beat the noise", float(C[-1]["p1"]) > float(C[0]["max"]), f"{C[-1]['p1']} vs {C[0]['max']}")
    print("ALL OK" if not bad else f"{bad} FAILED"); raise SystemExit(bool(bad))
