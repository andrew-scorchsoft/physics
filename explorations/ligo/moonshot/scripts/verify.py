"""Reruns the main numbers in under a minute. Needs numpy, scipy and mpmath. No detector data, no network."""
import csv, os
import numpy as np
import comb, kerr_ladder as K, ladder, hawking_check

bad = 0
def check(name, ok, note=""):
    global bad; bad += not ok; print("ok  " if ok else "FAIL", name, note)

rows, r = K.main(); t = {x[0]: x for x in rows}
check("spacing: first law matches the exact level formula", all(abs(K.spacing(a, K.CHI)/K.spacing_from_levels(a, K.CHI) - 1) < 1e-9 for _, a in K.ALPHAS))
check("8 pi delay is 9.89 ms", abs(r["T8"] - 9.886) < 0.01, f"{r['T8']:.3f}")
check("published window covers alpha 0.83 to 20.7", abs(r["a_lo"] - .828) < .01 and abs(r["a_hi"] - 20.70) < .02)
worst = {n: np.exp(-4*np.pi*1.5*x[4]) for n, x in t.items()}
check("4 ln 2 still exceeds the weakest per-delay limit (0.077) in the worst case", worst["4 ln 2"] > 0.077, f"{worst['4 ln 2']:.3f}")
check("8 pi returns at least 0.75 in the worst case", worst["8 pi"] > 0.75, f"{worst['8 pi']:.3f}")

rows, rep = comb.main()
for x in rows:
    if np.isfinite(x[4]): check(f"time domain vs theorem: {x[0]}, decay {x[1]}", abs(x[3] - x[4]) < 0.025, f"{x[3]:.3f} vs {x[4]:.3f}")
check("weakest case: prompt equals first return", abs([x for x in rows if x[0].startswith("weakest")][0][2] - 0.618) < 0.02)
check("counterexample: same absorption, delays 0, 1, 5, 50", rep["absorption identical"] < 1e-12 and list(rep["first return (units of T) for inner factor z^k"].values()) == [0, 1, 5, 50])
for k in ("energy: sum r_n^2, 1-mean(A)", "autocorrelation lag 1, -A_1", "Jensen bound, outer r_0"): check(k, abs(rep[k][0] - rep[k][1]) < 1e-9)

L = ladder.main()
check("harmonic ladder: a strong drive changes nothing", all(abs(x[4] - 1) < 1e-3 for x in L if x[0] == "harmonic"))
check("random ladder: moving 2 levels kills the return", all(abs(x[4]) < 0.3 for x in L if x[0] != "harmonic" and x[2] > 1.5))
h, p = hawking_check.rate(); fit = K.alpha_crit(0)*K.kappa(0)/(8*np.pi); q = sum(h.values())/fit
check("our zero-spin Hawking rate is 1.40 times the published fit", abs(q - 1.395) < .02, f"{q:.3f}")

R = os.path.join(comb.OUT, "residual_8pi.csv"); left = [float(x["snr_left"]) for x in csv.DictReader(open(R))]
check("stored: an SNR 50 return leaves at least 33 after refitting (published residual: 6.86)", min(left) > 33, f"{min(left)}")
C = list(csv.DictReader(open(os.path.join(comb.OUT, "calibration.csv"))))
check("stored: fake SNR 45 returns always beat the noise", float(C[-1]["p1"]) > float(C[0]["max"]), f"{C[-1]['p1']} vs {C[0]['max']}")
print("ALL OK" if not bad else f"{bad} FAILED"); raise SystemExit(bool(bad))
