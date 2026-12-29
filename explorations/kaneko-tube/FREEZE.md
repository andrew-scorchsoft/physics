# D252 forecast before fresh simulations · 29 December 2026

OpenAI Codex lead. Already seen G13, earlier simulation reports, public data, code and fits, occupancy estimates and preliminary concern about volume rounding. Synthetic only.

At ε=.03 and nₖ=4200 (T≈13.384), six-layer count, original layer, official tube:

1. **Primary P52**. At least 14/18 independent element RMS curves fall over windows 1–3 and have slope above +0.05 over 5–7 (last omitted). At most even odds give one-sided tail .01545 or less. Fewer fails.
2. At least 4/6 disjoint consecutive trios have K falling over 1–3 and rising over BOTH 5–8 and 5–7. Only 6/6 rejects even odds at .05. Separately predict mean trio K slope 1–7 at least .06 below A.
3. Predict mean over trios of log[(K/A at 4200)/(K/A at nested 3000)] in window 7 below −.20. Tripling late occupancy suggests a noise factor near 1/√3 under independent centred median sampling. Persistent signal and dependence could erase much of this effect. This tests aperture only on the same evolution.

Only (1) confirmatory. Missed thresholds fail, strict signs use deadband 1e−8. Missing, nonfinite or invalidated measurements make affected forecast inconclusive. No replacing seeds. Independent reduction by second agent.

PCG64 NumPy default_rng, Poisson mean nₖ/ε, inverse time and radial sampling, sorted. First seed plus consecutive offsets. Settings (ε,nₖ,first,number):

    .03  4200 1329000 18
    .025 1500 1329100 6
    .04  3000 1329200 6
    .05  6000 1329300 6
    .1   3000 1329400 6
    .01   500 1329500 3

Restrict to nested 3000 and 1000 where smaller, never extra replicates. If resources prevent completion finish whole trios in order within settings and report omissions. No test of P15.

Both §6 lists (exact decimals, analytic F₀), same points for clamped ones t<1 without tip, compact ones t<.7 and unit point inserted at origin with all other values free. Compare count, release grid (step .01, midpoints, zero from 60) and smooth volume. Float64. Check small cases against independent direct recursion (absolute plus relative tolerance 2e−8), public signed slopes to .0001 and restriction invariance.

Bin and window rules of retard_analyze2.py. K,H,A as comparison.py. G=exp(mean log max(|φ|,1e−100)) and R on raw elements inside exact windows. Report zeros. Average G,R slopes across runs. Unweighted OLS of log amplitudes including intercept per ℓₖ. No dropping zeros in tests. Include all windows, last four, same minus last, 1–3, 4–6, 4–7, 5–7 where available. Compare radius 1. Leave-one-run-out sensitivity for pooled K and whole-run scatter, no elementwise standard errors.

Secondary at .03 and .05, original layer: train log-linear in time versus log-linear in log time versus flat (last log value) on windows 4–6. Compare mean absolute log errors for unseen windows 7 onward with and without terminal. Score K and R per trio (R via mean log amplitude). Include deterministic zero-noise mean, non-growing and tiny exact checks.
