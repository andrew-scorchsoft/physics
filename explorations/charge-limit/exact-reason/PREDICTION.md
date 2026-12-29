# Prediction: the peak at lowest energy 16

**Written on 28 December 2026, before any run at this value.** CONJECTURE. Whoever runs it should do so without being told the number.

**The case.** The 2017 edge field, μ = a(1+r²)^(-4), temperature zero, scalar with Δ = 16. Find the first peak, over the strength a, of the critical charge q_c(a), on the family joined to the onset. This is the same quantity as the 0.98220, 0.98566, 0.99513, 0.99990 and 1.00218 in Gravity 32.

> **Peak of q_c/q_W at Δ = 16: 1.0032 ± 0.0003.** It should sit at a strength of about 7.16, give or take 0.04.

**What would refute it:** a converged peak below 1.0029 or above 1.0035.

## Where the number comes from

- **Derived:** for very heavy particles, (q_c/q_W − 1) × Δ → 0.0513 for this field. Nothing is fitted there.
- **Not derived:** the terms in 1/Δ² and beyond. They're read from the measured peaks at Δ = 4 to 7. So this tests the heavy limit, not a complete formula.

| What you assume | Δ = 10 | Δ = 12 | Δ = 16 |
| --- | --- | --- | --- |
| **This prediction** | 1.0038 | 1.0038 | **1.0032** |
| The old product rule | 1.0007 | about 1.001 | about 1.0013 |
| The measured trend carried on in a straight line, no theory | 1.0044 | 1.0046 | 1.0043 |
| Same fit, but with a heavy limit of 0 in place of 0.0513 | 1.0036 | 1.0034 | 1.0026 |
| Same fit, with a heavy limit of 0.11 | 1.0042 | 1.0043 | 1.0040 |

So the peak should stop rising near Δ = 11, at about 1.0039, and then come back down. Δ = 16 is named because Δ = 10 and 12 barely depend on the derived part.

## How to run it

- **Code:** `explorations/charge-limit/heavy/repeat/critical-charge`. `fc.py` has the fold finder (`scan`, `tofold`, `stepa`), and `g1.py` steps the fold in a. It uses `ad.py`, `sv.py` and `t2.py` beside it. This is the code that gave 1.0021841 at Δ = 7.
- **Settings:** n = 8, box ln r = −4 to 7, as for Δ = 7. The solution files aren't in the repo, so rebuild a start with `run.py`.
- **Path:** start at 1.01 q_W for Δ = 7 or 8, near a = 7.3, where the family has no early fold. Raise Δ in steps of 0.25 to 0.5 at fixed q/q_W, regridding on the star each time. At Δ = 16 move to a ≈ 7.16, lower q through the fold, then step a by 0.005 to find the top.
- **Resolution:** the star shrinks like 1/√Δ, so it's about 1.5 times narrower than at Δ = 7. Use at least the grids used there (39×123 and 55×173, core-following) and show that two agree to 5 × 10⁻⁵.
- **Check first:** get 1.00218 at Δ = 7 again. Record Δ = 10 and 12 on the way.
- **Memory:** the fine runs took up to 4.7 GB each, so run one at a time.
- **Second code:** `explorations/charge-limit/light/code`, which gave 1.002178 at Δ = 7 (`climb2.py`, `qtop.py`).
