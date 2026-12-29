# Can a random web carry a wave whose mass varies? What I could build

*One AI agent, 28 December 2026. Nobody else has checked this. No literature search was part of this job, so nothing here is claimed as new. Proofs are in [PROOF.md](PROOF.md). [KILL.md](KILL.md) was written first.*

## Short answer, for two dimensions

**Yes if "right on average" may be nearly right. No if it must be exactly right for every background, however rough. In between, exactness is possible with far less noise than the usual rule.**

1. **As frozen, the question has a trivial yes.** Take the usual noisy sum and cut it off at N + 1, with N the number of points in between. That passes R1, R2 (approximate) and R3, and it's useless. So those three tests don't pick out a good rule. PROVED.
2. **There's also an honest, cheap yes (kill test K1).** Read light-cone coordinates off the order, fill in the mass from the nearest points, and solve the ordinary wave equation. At a step and for a slow change its error *falls* with time, out to 80 spacings, while the usual sum's grows about 100,000 times larger. NUMERICAL. A version of it can never grow faster than the square root of the number of points, for any background with μ ≤ ρ/4. PROVED.
3. **Exactly right for every background, and quiet at every uniform mass at once, is possible.** One rule does both, from order and labels alone. PROVED. So exactness doesn't force the usual sum, and doesn't force growing noise there.
4. **Exactly right for every background, and quiet at every background, is impossible.** Growth of the usual kind is forced on some backgrounds that vary faster than the web's spacing. PROVED. It holds even if the rule may use the coordinates, so it has nothing to do with causal order.

**The surprise test:** (2) isn't one, and we should say so. (4) is a clean no-go, but the reason is plain once seen: a web that samples the mass point by point can't be exactly right about what lies between the points without paying in noise.

## Claims

| # | Claim | Label | How checked |
| --- | --- | --- | --- |
| 1 | The cut-off sum passes R1, R3 for every background, and R2 (approximate) | PROVED | On paper |
| 2 | **Rule U**: exact at every density for every bounded background, order-only. At uniform mass m its mean square falls like 1/τ, for all m > 0 at once. It stays bounded if the mass is uniform outside a bounded region of spacetime | PROVED | Mean checked to 0.0007 at one step in time. Noise at m = 1, τ = 6: 0.1855 found, 0.1854 predicted |
| 3 | A rule that uses only the labels, ½Σ(−1/2ρ)^k e_k/k!, is exact and quiet for every mass that varies along one light-cone direction. It includes a jump across a light ray | PROVED | `check3.py`: mean and mean square agree to about 1% or better |
| 4 | **Rule X**: as U, with a reference that follows the background. Exact for every bounded background, if the rule also knows left from right | PROVED | 1 million webs: −0.2453 ± 0.0006 (true −0.2453), 0.0028 ± 0.0009 (true 0.0028). Second program agrees |
| 5 | The same from order alone | Proof sketch only, so CONJECTURE | Not simulated |
| 6 | X stays quiet at a step if the jump in μ is up to about ρ, and grows exponentially for jumps of about 4ρ | NUMERICAL | Two programs for the first part, one for the second |
| 7 | **Rule M** (rebuild, then make the background monotone): \|M\| ≤ 2.4 + 0.8√N for every web and every background, if μ ≤ ρ/4. Its average tends to the true wave for steps and one-way changes | PROVED, except that one step uses a known fact about 2D orders that I haven't written out | Bound tested on 210 awkward cases. Largest value seen 0.46 |
| 8 | The rebuilt rule's error falls with τ at a step and for one-way slow changes, and falls like ρ^(−1/2) | NUMERICAL | Two programs, up to τ = 80. From the order matrix alone up to τ = 40 |
| 9 | **No-go.** A rule exact for every smooth background within Δ of m² has mean square at least M_Δ(τ), growing like exp(σ_Δτ) with σ_Δ ≈ Δ²/4mρ, on backgrounds whose true wave stays tame. Coordinates and randomness allowed | PROVED | `check3.py`: exact rules stay above the floor. The rebuilt rule goes below it, as a biased rule may |
| 10 | The same in 4D, but worse: infinite noise at a fixed time | CONJECTURE, leading-order calculation | None |
| 11 | If the background's gradient is at most Λ, the forced rate is about Λ²ℓ⁴/m, against m³ℓ²/4 for the usual sum | CONJECTURE | None |

## The numbers

Root mean square error, K minus the true wave, at density 1. In brackets, the median error.

**A step at rest: μ = 0.25 on one side, 1 on the other.**

| τ | True wave | Usual sum | Exact rule X | Rebuilt rule R |
| --- | --- | --- | --- | --- |
| 10 | 0.058 | 0.20 (0.10) | 0.126 (0.069) | 0.048 (0.032) |
| 20 | −0.0044 | 0.35 (0.17) | 0.041 (0.022) | 0.018 (0.013) |
| 40 | 0.0019 | 3.1 (1.0) | 0.010 (0.005) | 0.0031 (0.0019) |
| 60 | 0.0040 | 30 (8.4) | 0.0051 (0.0021) | 0.0017 (0.0011) |
| 80 | −0.0019 | **315** (68) | **0.0034** (0.0015) | **0.0017** (0.0010) |

100 to 400 webs per row, so the errors are good to about 5 to 25%. The second program gives 0.41, 0.040 and 0.017 at τ = 20, and 2.9, 0.013 and 0.0029 at τ = 40.

**Other backgrounds, at the longest time run.**

| Background | τ | Usual sum | X | R |
| --- | --- | --- | --- | --- |
| Mass switches on, μ from 0.25 to 1 halfway | 60 | 5.2 | 0.082 | 0.021 |
| Mass drops, 1 to 0.25 | 60 | 3.9 | 0.080 | 0.027 |
| Slow one-way change, 0.24 to 0.96 over about 10 | 80 | 76 | 0.051 at τ = 30 | 0.0075 |
| Moving step, 0.5 to 2 | 60 | 1.2 million | 1.2 (median 0.12) | 0.021 |
| Ripple, 80% deep, wavelength 3 | 80 | 5,800 | 56 at τ = 35, **growing** | 0.067 |
| Strong step, 0.25 to 4 | 40 | 5×10¹² | 4×10⁷, **growing** | 0.0065 |

**Closer points, same physics (τ = 10, the step above).** Density 1, 4, 16: R's error is 0.048, 0.019, 0.009. The usual sum's is 0.20, 0.062, 0.027.

**From the order alone.** At τ = 20 the rule that never sees a coordinate has error 0.0187 ± 0.0007, against 0.0171 ± 0.0006 with true left and right.

**Labels scattered at random, 1 ± D point by point (the roughest background).** Root mean square at τ = 30:

| D | Floor (claim 9) | Exact rule, fixed reference | Usual sum | X | Rebuilt R (not exact) |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 0.18 | 0.40 | 15 | 54 | 0.11 |
| 1 | 3.9 | 24 | 170 | 320,000 | 0.44 |

## How the rules work

**U and X: let half the points choose, and the other half measure.** The usual sum is exact but noisy. You can add anything whose average is zero. Lead (a) was: take away the sum with a reference mass, and add back the exact quiet answer for that mass. If the reference is chosen from the same points, the average is spoilt. So split the points at random. Half pick the reference. The other half, which are independent of them, do the sum. Averaging over all splits leaves one fixed rule. X does the same with a reference that varies. The quiet answer for a varying reference is the sum averaged over all ways of re-pairing the points' two light-cone ranks, and that average is itself a small wave equation on the ranks.

**R and M: solve the wave equation on the ranks.** In 2D the order gives each point's rank in each light-cone direction, up to an overall flip and small ambiguities. Rank over density is a coordinate, good to about one spacing.

## Kill tests

| Test | Result |
| --- | --- |
| **K1. Cheap yes** | **Triggered**, for "approximate". Claims 1, 7 and 8 |
| **K2. No-go** | **Triggered**, for "exact for all backgrounds, rough ones included". Claim 9 |
| **K3. Known** | Not my job. The search agent should look for claim 9 as *sampling noise of unbiased estimators* and *Bessel or Cramér–Rao bounds for Poisson sampling*, and for claims 2 to 4 as *cross-fitting*, *control variates* and *Rao–Blackwell* |
| **K4. Only on paper** | Not my job. At real masses, claim 9's rate is at most the usual sum's |
| **K5. Second program** | Agrees on R, X and the usual sum. It wasn't run on ripples or strong steps |

**The leads I was given.** (a) works, once the points are split. With one fixed reference mass it's quiet at that mass only (KNOWN from Gravity 13). A single uniform reference still grows at a step, seen in the runs. (b) works, and it's the cheap yes. (c) is FALSE as first put: exactness forces neither the usual sum nor noise at uniform mass. It's true in the form of claim 9.

## The exact class, and every way out of the no-go

**The class.** Two dimensions, a Poisson web, any m > 0 and Δ > 0. Any rule for the wave between two points, of any form, that sees the background only at the web's points and is exactly right on average for every smooth background between m² − Δ and m² + Δ. This is not a no-go for all grainy spacetimes.

**Ways out:**
1. **A tiny error in the average.** The bound vanishes for any fixed error, however small. The rebuilt rule gets out here.
2. **Fewer backgrounds.** Exact only for uniform masses, or masses varying along a light ray, or perhaps for backgrounds with no detail finer than the spacing.
3. **The rule sees more than point labels**, such as the background averaged round each point.
4. **A web that isn't random in the Poisson way**, where the gaps are limited. Not studied.
5. **Say that a background finer than the web has no meaning.** That's the usual causal set view. Then exactness for all smooth backgrounds was never a fair demand.

## Four dimensions, on paper only

- **The trivial yes** carries over for a smooth source and detector, with the average right only as density grows. CONJECTURE (Gravity 13: the 4D sum over links isn't exact at fixed density).
- **The rebuilt rule should work too.** Volumes between pairs of points fix proper times to about ℓ²/τ, so the coordinates can be recovered. The spike on the light cone doesn't depend on the mass, and Gravity 13's kernel already carries it with links. Only the smooth part inside the cone needs the rebuilt background. CONJECTURE. The rule would be a long recipe, not a formula.
- **Rules U and X don't carry over.** They need a quiet rule that's exact at each uniform mass, and Gravity 13 says bounded order-only weights can't be. They also use the split into two independent ranks, which only 2D has.
- **The no-go gets stronger.** Claim 10.

## The better question

"Is there a rule with the right average and quiet noise?" is too easy. What survives:

1. **Uniform accuracy.** Prove that the rebuilt rule's error stays small at every time at once, not just that it's bounded by √N. That's what the runs show, and what R3 was meant to capture.
2. **The price of exactness for smooth backgrounds.** Is claim 11's rate right? Can a rule be exact for all backgrounds with no detail below some length λ > ℓ and have no exponential growth?
3. **A rule that's a law.** R and M solve a new problem for each pair of points, using everything between them. Is there a quiet rule that steps from point to point? Gravity 13 rules out a large class at uniform mass already.
4. **4D without rebuilding.** One formula, not a recipe, for a step between two masses.

## Weakest steps, for a referee

1. **Claim 9, step 1 in PROOF.md.** "If a cell is empty, the rule can't depend on its sign, so the empty cells drop out." Everything rests on this and on Bessel's inequality. Then step 2, the limit of small cells.
2. **Corollary 8**, one background for all times. The patching is short.
3. **Lemma 5.** The summation by parts, and the bound for s < n/4.
4. **Theorem 5(b).** It leans on the structure of 2D orders, not written out.
5. **Claim 2(d)**, when the half that chooses gets the reference wrong.
6. **Proposition 4′** isn't a full proof. I found the end points awkward.
7. **X's quietness at a step is only NUMERICAL.** An estimate says that noise fed along the join multiplies by about 0.2 per pass at a jump of 0.75ρ and by more than 1 at 3.75ρ. The runs fit that.
8. **R might still grow very slowly** where the mass varies everywhere for ever. Random media do that. I saw none by τ = 80, even for the strong ripple. M can't grow exponentially (claim 7), but only for μ ≤ ρ/4. Most runs above are outside that range, and use R.

## What failed

| Idea | Verdict |
| --- | --- |
| One uniform reference, at a step | Exact, but noise grows: 29.5 at τ = 12 against 1.4 for the usual sum (μ = 0.5 and 2) |
| X where the mass changes on the scale of the spacing | Worse than the usual sum: 56 against 17 at τ = 35 on the ripple. Only half the points measure, so each counts double |
| X seen from a fast-moving interval | Its error rises: 0.085, 0.11, 0.24, 0.60 at speeds 0, 0.6, 0.9, 0.97 (slow ripple, τ = 20). "Nearest" is judged in the interval's own frame. R hardly notices |
| Making X order-only by simply reading off left and right | Not exact in general. Turning a block round isn't a symmetry of the web's statistics |

## Does it meet the bar?

No. It answers the frozen question in 2D, mostly by showing that it was too easy or too strict. The no-go and the exact rule may be useful to people who study waves on causal sets.

## Files

- `sim.cpp`: all rules, first program. `runs.sh`: every run. `results.out`: every result.
- `check2.py`, `check2.out`: second program, no shared code.
- `check3.py`, `check3.out`, `bound.py`: Lemma 5, the label-only rule, and the noise floor.
