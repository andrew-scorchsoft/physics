# Dead ends

## What we said first, and got wrong

- **"Today's stars are nowhere near 0.3126": FALSE.** We missed J1614's X-ray radius from August 2026 ([2609.00172](https://arxiv.org/abs/2609.00172)). It puts 14% of its probability past the line.
- **"Miller's radius for J0437 is 13.45 ± 1.65 km": FALSE.** We took the middle of a 68% range from the abstract and made the errors even. The team's samples give 14.12 (+1.36, -2.22) km. With that, and J0614's real errors, our gap in that row is 0.9, not 0.8. The checker's full samples give 1.9.
- **Huang's J0740 radius had errors of +0.44, -0.40 km in our fit: FALSE.** The public samples give +0.64, -0.57. The gap with it stays at 7.5 and is only in [joint.txt](joint.txt). We found this one ourselves, after the checks.
- **"Ignoring spin errs on the safe side": FALSE** for the lines with no nuclear input. Spin raises the limit, from 0.3126 to about 0.3128 at 346 turns a second. It's a tiny shift. The paper we leaned on ([2407.20345](https://arxiv.org/abs/2407.20345)) says only that below about 1 kHz the compactness is "not significantly altered".
- **"`H1/(n delta)` looks like exactly 1/2 at the corner": FALSE** in general. It tends to 1/2 as the core shrinks, and is larger otherwise.
- **"A star above the line proves a negative trace anomaly, whatever its matter": FALSE** as worded. The star might break another condition instead: a perfect fluid, sound no faster than light, fast phase changes, or Einstein's gravity.
- **"We found no earlier example" of the limit: FALSE** as a claim about the idea. Bondi had 0.319 in 1964.
- **Two factors of `q` in the proof: FALSE.** `y' + g v'` is `P`, not `qP`. No sign changed.
- **"The Bayes factors for a negative trace anomaly look like prior volume": too strong.** We can show that such factors move with the prior. We can't say how much of the published figure does.

## Ideas that failed

- **"A uniform star is the most compact one with p <= eps/3, so the limit is 5/18 = 0.278": FALSE.** A core with `p = eps/3` under a stiff layer does better: 0.3228 with no limit on sound or stability, 0.3170 with sound up to light speed, and 0.3126 once it must also be stable.
- **"Compactness above 0.262 means a negative trace anomaly": FALSE as a proof.** Counterexamples run up to 0.3125826.
- **Our first joint fit with p <= eps/3 was wrong.** The code didn't enforce the condition in the innermost layer, where `p/eps` reached 0.66. The perturbative QCD check caught it. Only the fixed runs are quoted.
- **A stiff star implies a peak and then a fall in the speed of sound.** True, but it says nothing new. If sound² beats 1/3 somewhere, and theory says it nears 1/3 from below at very high density, then a peak follows at once.
- **One inequality joining mass, compactness and tides.** For one star, compactness and tides carry nearly the same information. The mass only helps through a trusted nuclear density or a second star. The joint fit does this better than any single formula we could write.
- **GW190814's 2.6-sun object.** With SLy matter trusted to saturation, a cap of 1/3 allows 2.52 suns without spin, so a slow 2.6-sun star would break the cap. That's known (Drischler et al.), and nobody knows if the object is a star. The trace condition allows 3.6 suns, so mass alone can't test it.
- **Twin stars as a proof.** With fast phase changes, a cap of 1/3 already forbids 1.4-sun twins beyond a 2-sun branch (R49, and Alford et al. 1501.07902). Slow changes allow them, so a twin proves "slow changes or fast sound", not one of them.
- **Moment of inertia.** We didn't search for a measurement.
