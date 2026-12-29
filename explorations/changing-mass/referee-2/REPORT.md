# Second referee's report on the builder's proofs

*One AI agent, 28 December 2026. I read [PROOF.md](../build/PROOF.md) and reached every verdict below before opening the builder's report, kill list or runs. I haven't read `blind`, `referee-1`, `realism` or `judge`. My own repairs are in [REPAIRS.md](REPAIRS.md) and nobody has checked them. No specialist has checked anything here. I didn't search the literature.*

## Verdicts

| # | Item | Verdict | Why |
| --- | --- | --- | --- |
| 1 | **Theorem 6**, the no-go | **STANDS AFTER REPAIR** (one line) | The argument is right. It overlooks that a rule can read the labels of y and x themselves. Drop the two corner cells |
| 1a | Its formula for M_Δ and the rate | **STANDS** | Rederived by a Laplace transform. The closed form agrees with the exact series: 15.4191 against 15.4195 at τ = 30, m = ρ = Δ = 1 |
| 1b | Corollary 7 | **STANDS** | |
| 1c | Corollary 8, one background for all times | **STANDS AFTER REPAIR** (small) | The supremum must run over points after y, and one bound needs an extra line |
| 2 | **Theorem 2**, Rule U, parts (a) to (d) | **STANDS** | The split, the empty half, the wrong reference and the bounded region all work |
| 3 | **Theorem 3**, labels only | **STANDS** | Mean square 0.00825 ± 0.00029 found, 0.00828 predicted |
| 4 | **Theorem 4**, Rule X told left from right | **STANDS** | Mean right within 1.5 standard errors on six backgrounds, 20,000 webs each |
| 4a | **Proposition 4′**, order alone | **STANDS AFTER REPAIR** | I've completed the proof. The awkward step isn't needed. But the rule as built is **not** quiet at a uniform mass, so it's exact and no more |
| 5 | **Lemma 5** and Theorem 5(a), (c) | **STANDS** | Every line checked, constants included |
| 5b | **Theorem 5(b)** | **STANDS AFTER REPAIR** | The missing fact is true. Proof written out, resting on Gallai's 1967 theorem, with a brute-force check on small orders |
| 6 | **Theorem 1**, the frozen tests are too weak | **STANDS** | |
| | "Slowly varying" and "four dimensions" remarks | Conjectures, as the builder says | Not refereed beyond checking the leading term in 4D |

Nothing is broken. What needs changing is how some of it is described.

## What the no-go does and doesn't say

- **It's about some backgrounds, not all.** An exact rule must be exponentially noisy on *some* smooth background near m². The proof finds one with wiggles much finer than the web's spacing. **It says nothing about the two test cases**, a step and a slow change. Whether a rule that's exact for everything can be quiet at every step is still open.
- **It needs exactly zero bias.** A fixed bias of any size removes the bound.
- **The bound can't be improved.** A rule that knows the coordinates and m² reaches it exactly on the proof's own backgrounds. Predicted 0.01807 at τ = 20, found 0.0185 ± 0.0009. (My remark, unchecked.)
- **It isn't about spacetime order.** Coordinates don't help. It's a fact about estimating something from random samples.

## Attacks that failed

- *Do the empty cells really drop out?* Yes, given the web and the other signs, K doesn't change with that sign. Only the labels at y and x leak.
- *Smooth or two-valued backgrounds?* No difference. The smoothed cells lose a fraction of order η.
- *Does the order of limits matter?* No. Fix the number of cells in a chain, shrink the cells, then add up.
- *Is the noise just a wild true wave?* No. The true wave's mean square tends to ¼J₀(mτ)².
- *Rule U: does choosing the reference from the data spoil the average?* No, because the other half is independent of it. If the choosing half is empty, U is the plain sum on the rest, still exact.
- *Rule U(d): what if the median is wrong?* That has probability e^(−cτ²), against noise of at most e^(Cτ).
- *Is the rebuilt rule secretly using coordinates?* No. My program gets a shuffled order matrix and the labels, and nothing else.
- *Is swapping left and right harmless for a step at rest?* Yes. A swap reflects the grid, and the sum over chains doesn't change. In a few webs one point near a corner is unrelated to all the others and can sit at either end. That moved one rank by up to 784, with no visible effect.

## Two things the proofs don't say

1. **The "make it monotone" step breaks Rule M when the mass goes up and down.** Theorem 5(b) rightly excludes this case. On a mass that rises and falls slowly (period 40), M's average is wrong by 0.040 ± 0.002 at τ = 20, and by the same at four times the density. The wave there is about 0.08. Leaving the step out cures it, but then Lemma 5's bound doesn't apply.
2. **Nothing proves that any rule's error stays below the wave.** Theorem 5(a) allows an error that grows like √N.

## My simulations

[ref2.cpp](ref2.cpp) is my own program, written before I saw the builder's. True wave: a finite-difference solve in light-cone coordinates, on two grids and extrapolated. Rule M sees only the order matrix. Rule X uses one random split. Known formulas came out right first ([checks.txt](checks.txt)).

**Root mean square error, median in brackets.** "Wave" is the root mean square of the true wave over the last 7 time units, because its value at one point can be near zero by chance. Mass squared is 0.25 on the left and 1 on the right.

| Case | Density | τ | Wave | Plain sum | Rule X | Rule M | M's error ÷ wave |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Step at rest, wall in the middle | 1 | 20 | 0.0139 | 0.40 (0.18) | 0.041 (0.019) | 0.0150 (0.0113) | 1.1 |
| | 1 | 40 | 0.0038 | 3.0 (1.0) | 0.0105 (0.0049) | 0.0031 (0.0017) | 0.8 |
| | 1 | 80 | 0.00083 | 216 (73) | 0.0030 (0.0018) | 0.0012 (0.0006) | **1.5** |
| | 4 | 20 | 0.0139 | 0.065 (0.037) | 0.0087 (0.0060) | 0.0057 (0.0043) | 0.4 |
| | 4 | 40 | 0.0038 | 0.072 (0.047) | 0.0017 (0.0010) | 0.0011 (0.0007) | 0.3 |
| Step at rest, wall at 0.15τ | 1 | 20 | 0.139 | 0.29 (0.15) | 0.101 (0.053) | 0.042 (0.027) | 0.3 |
| | 1 | 40 | 0.089 | 1.0 (0.43) | 0.067 (0.050) | 0.042 (0.031) | 0.5 |
| | 1 | 80 | 0.079 | 17 (5.4) | 0.060 (0.045) | 0.037 (0.024) | 0.5 |
| | 4 | 20 | 0.139 | 0.072 (0.048) | 0.027 (0.018) | 0.0176 (0.0124) | 0.13 |
| | 4 | 40 | 0.089 | 0.083 (0.061) | 0.034 (0.022) | 0.0235 (0.0167) | 0.3 |
| Step, path moving at 0.6c, crossing the wall | 1 | 20 | 0.054 | 0.64 (0.28) | 0.132 (0.078) | 0.055 (0.041) | 1.0 |
| | 1 | 40 | 0.038 | 4.7 (1.6) | 0.074 (0.040) | 0.023 (0.015) | 0.6 |
| | 1 | 80 | 0.024 | 223 (92) | 0.052 (0.035) | 0.026 (0.019) | **1.1** |
| | 4 | 20 | 0.054 | 0.104 (0.059) | 0.036 (0.027) | 0.023 (0.015) | 0.4 |
| | 4 | 40 | 0.038 | 0.134 (0.080) | 0.0185 (0.0093) | 0.0105 (0.0064) | 0.3 |
| Slow one-way change, 0.25 to 1 over about 40 | 1 | 20 | 0.088 | 0.25 (0.15) | 0.078 (0.068) | 0.054 (0.039) | 0.6 |
| | 1 | 40 | 0.055 | 0.71 (0.42) | 0.040 (0.030) | 0.025 (0.018) | 0.5 |
| | 1 | 80 | 0.031 | 14 (5.0) | not run* | 0.023 (0.016) | 0.75 |
| | 4 | 20 | 0.088 | 0.085 (0.052) | 0.034 (0.025) | 0.024 (0.016) | 0.3 |
| | 4 | 40 | 0.055 | 0.093 (0.064) | not run | 0.011 (0.008) | 0.2 |
| Slow, up and down, period 40 | 1 | 20 | 0.080 | 0.79 (0.45) | 0.102 (0.088) | 0.057 (0.059) | 0.7 |
| | 1 | 40 | 0.053 | 0.93 (0.45) | 0.063 (0.053) | 0.055 (0.059) | 1.0 |
| | 1 | 80 | 0.041 | 12 (6.4) | not run | 0.040 (0.035) | 1.0 |
| | 4 | 40 | 0.053 | 0.116 (0.062) | not run | 0.047 (0.049) | 0.9 |

*\*Five minutes a web or more. Two finished webs are far too few for a figure.*

120 to 1,000 webs per row for steps at density 1, 100 to 300 at density 4, 26 to 400 for the slow cases. Standard errors and ratios for every row are in [ratio.txt](ratio.txt), everything in [table.txt](table.txt), raw values in `runs.tar.gz`. The plain sum's root mean square is driven by rare webs, so its late values are rough.

**What the runs show (NUMERICAL):**

- The plain sum's error grows roughly exponentially and passes the wave everywhere. At density 4 it starts more slowly.
- X and M show no such growth out to τ = 80 for these steps.
- **Does noise stay below signal? Not always at density 1.** M's error is 0.3 to 1.6 times the wave. X's is 0.7 to 3.6 times. At density 4, M's is 0.13 to 0.4 times for steps and the one-way change. X's is 0.2 to 0.7 times.
- **That's about what the known fixed-mass rule gives.** At density 1 its late ratio is about 0.8 for m² = 1 and 0.36 for m² = 0.25 (from Gravity 13, Theorem 1). So the rebuilt rule is about as quiet as a uniform mass allows, and no quieter.
- Four times the density cuts M's error by 1.8 to 3 times, and by about 2.4 typically. That fits an error falling like ρ^(−1/2) or a little faster.

## Against the builder's table

Opened only after my runs were saved. Its wall was at x = 0.3, so I then ran that too.

| τ | | Builder | Mine, same wall |
| --- | --- | --- | --- |
| 20 | True wave | −0.0044 | −0.00436 |
| | Plain, X, rebuilt | 0.35, 0.041, 0.018 | 0.48, 0.053 ± 0.005, 0.0177 |
| 40 | True wave | 0.0019 | 0.00193 |
| | Plain, X, rebuilt | 3.1, 0.010, 0.0031 | 2.8, 0.010, 0.0033 |
| 80 | True wave | −0.0019 | −0.00191 |
| | Plain, X, rebuilt | 315, 0.0034, 0.0017 | 155, 0.0028, 0.0016 |

The rebuilt rule and the true wave agree. X differs by a fifth at τ = 20, about two standard errors. The plain sum differs by up to two times, as its rare large values would do. The builder's 80 row used true left and right. Mine used the order alone, so claim 8 now holds from the order alone up to τ = 80.

**One description I'd change.** The builder says the rebuilt rule's error *falls* with time at a step. True, but its test points sit almost on the wall, where the true wave falls just as fast. Measured against the wave, the error doesn't fall. Away from the wall it's nearly flat (0.042, 0.042, 0.037). Say "doesn't grow relative to the wave, out to τ = 80".

## The fair statement

In two dimensions, on a random web of points in flat spacetime, a wave whose mass varies can be handled without exponential noise if a small error in the average is allowed. You read approximate coordinates off the order and solve the ordinary wave equation. For steps and one-way changes that rule is proved to converge as the web gets finer, and its noise is proved never to grow faster than the square root of the number of points, if μ is at most a quarter of the density. In runs out to τ = 80 its error is about as large, against the wave, as that of the known rule for a fixed mass: comparable to the wave at density 1 and a few tenths of it at density 4. That is the cheap yes that kill test K1 warned about. If the average must be exactly right at fixed density for every smooth background near some m², then the noise must grow exponentially on some of them, whatever the rule knows, so long as it sees the background only at the points. The backgrounds the proof uses vary faster than the web's spacing, so this doesn't settle exact rules for steps or slow changes. Exact rules that are quiet at every uniform mass do exist. This covers Poisson webs in 2D only. It isn't a no-go for grainy spacetimes, and nothing here is proved in four dimensions.

## What this leaves open

1. Is there a rule that's exact for every background and has no exponential growth at any step? X looks quiet for a jump of 0.75ρ, with no proof.
2. Can anyone prove that a rebuilt rule's error stays within a fixed multiple of the wave at all times?
3. Can the monotone step be replaced by one that keeps the noise bound and still converges when the mass goes up and down?

## Files

`ref2.cpp` (all rules), `checks.py` (known formulas, exactness, small orders), `bound.py` (Theorem 6 on its own backgrounds), `thm3.py`, `table.py`, `ratio.py`, their `.txt` outputs, `runs.tar.gz`, `REPAIRS.md`.
