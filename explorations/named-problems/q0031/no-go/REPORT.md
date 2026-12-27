# Q0031: does Lorentz-invariant discreteness make classical linear fields unstable?

**Answer: discreteness alone does not. Any linear rule that steps forward does, if its weights are constant, die off exponentially, or are a sum of both.**

**The fair one-line version, in the referee's words:** "In flat space, take any linear field rule that steps forward on a Poisson sprinkling, with weights that depend only on the order in between and are constant, exponentially decaying, or a sum of the two. The mean square of its response, averaged over sprinklings, grows exponentially in proper time, however weak the noise. Fields defined directly by a bounded kernel don't."

> **Now written up as [Gravity 13](../../../../papers/gravity/gravity-13/README.md)**, after [a second referee](../../final-checks/referee-growth/REPORT.md) and [a full search](../../final-checks/search-r100/REPORT.md). Claim B needed a new proof. The class of rules is wider than this page says: any bounded function of the count is covered too.

> **Refereed, then corrected, 27 December 2026.** [A separate AI agent](../../referee-nogo/REPORT.md) checked every step of Theorem A's proof and couldn't break it. We've made its corrections below. Two matter most. Claim I is true but says nothing about growth. Claim G was wrong to leave out our own m = 1 run, where the noise **falls**. Nobody has re-read the corrected text.

- Conjecture 7 of `../solve/REPORT.md` is true: the full operator grows for every ε > 0. This is now a theorem, and it covers far more than that family.
- The cure is not simply "use links". Johnston's massless 4D propagator is fine, because nothing is repeated. His **massive** propagator is a repeated sum, and it grows.
- There are Lorentz-invariant rules that do not grow. We found two kinds. Both avoid a local field equation.

**A second agent, given only the question, proved the same theorem on its own** ([blind report](../../blind-noise/REPORT.md)), by the same mechanism. It also gives an exact 2D growth rate for constant weights. Both agents are the same kind of AI, so they could share a blind spot. No specialist has checked this. Proofs are in `PROOF.md`. This has not met the project's bar.

| # | Claim | Label | How checked |
| --- | --- | --- | --- |
| A | If the weight between two elements depends only on the order between them and dies off exponentially with proper time (or is constant), the mean square grows exponentially. True for any number of layers, any weights, any ε, in every dimension ≥ 2 | PROVED | `PROOF.md`. Key step tested by two methods, `lemma.py` |
| B | In 4D, for small ε, the rms rate of the full L=5 operator is at least 1.29√ε per ℓ_k, the volume-only value. | PROVED as a lower bound, by a new proof. Equality is CONJECTURE | [Second referee's report](../../final-checks/referee-growth/REPORT.md), and the paper |
| C | Defining φ directly as (kernel) × (source), with any bounded order-only kernel, never grows exponentially | PROVED | One line, `PROOF.md` |
| D | Johnston's massive propagators grow, in 2D and 4D | PROVED (case of A) | `mass2d.py`, `predict.py` |
| E | At small mass the 4D rms rate is 0.127 m²ℓ | CONJECTURE (leading-order argument) | Runs agree at larger mass |
| F | exp(L) in 2D does not grow exponentially, and it has an explicit inverse exp(−L). So "every order-only field equation is unstable" is **false** | PROVED later, unrefereed | [`../escape`](../escape/REPORT.md), Theorem 2; `expL.py` |
| G | Adding a mass to exp(L) brings growth back, at every mass except at most one. Settled later: our run at m = 1 fell because it sits next to the one exception (m = 1.0597). Longer runs show it turning up again | PROVED later, unrefereed | [`../escape`](../escape/REPORT.md), Theorem 3 and `long.py` |
| H | At weak noise in 4D, the typical element grows like the rms, not just rare spikes. This isn't general: in the referee's 2D runs the typical element grows more slowly | NUMERICAL | Kurtosis near 3 in 4D, 13 to 300 in 2D |
| I | One single sprinkling contains exponentially large values with probability 1. **True but no evidence of growth:** there are infinitely many elements at each proper time, so even exp(L) does this | PROVED, a remark only | `PROOF.md`, extensions |

## 1. Why it happens

- Noise enters at a sprinkled point z and travels on to x. Both steps can be close to the light cone.
- In a Lorentz-invariant sprinkling, the steps of fixed proper length have infinite volume, one copy for every boost. So **any** strength of noise, however weak, has enough places to enter to win.
- The full operator has a second noise: the counts change too. The two noises interfere when the incoming and outgoing steps are nearly parallel. When the steps are boosted apart, the second one vanishes, because a link that jumps over z then spans a huge volume and has almost no weight.
- So the volume-only calculation is exact for widely boosted steps, and almost all steps are widely boosted.

**The key step, tested.** The table shows (count-noise part)/(volume-only part) for one inserted point.

| Rapidity gap | 0 | 0.8 | 2 | 3 | 4 | 6 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Links, m²ℓ² = 4 | 0.907 | 0.925 | 0.487 | 0.155 | 0.037 | 0.0014 | 0.00003 |
| L=5, ε = 0.3 | 8.02 | 1.83 | −0.03(3) | −0.05(2) | −0.017(8) | −0.002(1) | −0.0001(2) |

Direct simulation, adding a point to 150,000 sprinklings, gives totals 1.898 ± 0.036 and 1.890 ± 0.034 for links (predicted 1.907, 1.925). For L=5 it gives 9.1 ± 0.4 and 2.6 ± 0.4 (predicted 9.0, 2.8).

## 2. Attempts to kill the no-go

| Option | Does it grow? | Why |
| --- | --- | --- |
| Tuned weights, more layers | Yes, PROVED | Theorem A |
| Weights using longest chains, links or any other feature of the interval | Yes, PROVED, if they die off exponentially in proper time for every order, not just on average. (exp(−L) dies off on average and escapes) | Theorem A |
| ε shrinking with density | The rate is about 2.6 ℓ²/ℓ_k³ for the mean square. It goes to 0 if ℓ → 0 with ℓ_k ≫ (ℓ²T)^{1/3} | Fine as a limit, but not at fixed ℓ |
| Johnston, massless 4D | **No**, PROVED | Nothing is repeated. Relative noise falls: 14.6%, 9.8%, 7.3%, 7.4% at t = 4.5, 7.5, 10.5, 11.5 |
| Johnston, massive | Yes, PROVED | The mass is a repeated insertion, and each one lets noise in |
| Massive kernel written down directly as a function of the count | **No**, PROVED | Claim C. But any further linear coupling must again avoid repeated sums |
| exp(L) of [2604.24812](https://arxiv.org/abs/2604.24812), 2D massless | **No**, NUMERICAL | See below |
| Boguñá and Krioukov's local operator, [2506.18745](https://arxiv.org/abs/2506.18745) | Not tested, not covered | Its value at an element uses one chosen neighbour. [gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006) proves a sprinkling cannot single out a direction, so the choice is extra structure |
| Weights that use more than the interval between y and x | Not covered | Open |
| Symmetric or "square-root" forms | Not tested | BᵀB is not retarded, so it is a different problem |

So "don't invert B" is not the right lesson. The better one is "don't add a uniform mass or force by repeated insertion". We followed up the m = 1 run, and it was a finite-time effect: see [the escape report](../escape/REPORT.md).

**exp(L), started from one element.** 6 sprinklings of 8,000 elements.

| τ | 6 | 12 | 24 | 48 | 110 |
| --- | --- | --- | --- | --- | --- |
| exp(L), mean | 0.595 | 0.528 | 0.516 | 0.555 | 0.539 |
| exp(L), rms | 0.780 | 0.677 | 0.633 | 0.644 | 0.592 |
| exp(−L), rms | 0.331 | 0.186 | 0.116 | 0.070 | 0.038 |

- The noise in exp(L) fades relative to the mean.
- It escapes Theorem A because the entries of exp(−L) on one sprinkling fall only like a power of τ. The published claim that it is short-range is about its average.
- With a mass m = 0.7 it grows: rms 0.0566, 0.0667, 0.0865 (± 6%) at τ = 24, 40, 60.
- We know of no 4D version. In 4D the average of a link is already 1/□, so exponentiating it does not give a wave equation.

## 3. Johnston's massive propagators

**2D, chain sums.** The mean square is known exactly as a power series, so nothing is fitted. 24 sprinklings of 2,600 elements:

| τ | 12 | 24 | 40 | 60 |
| --- | --- | --- | --- | --- |
| m = 0.7, theory | 0.094 | 0.131 | 0.226 | 0.465 |
| m = 0.7, measured | 0.098 ± 0.007 | 0.136 ± 0.008 | 0.231 ± 0.02 | 0.432 ± 0.04 |
| m = 1, theory | 0.542 | 2.03 | 13.4 | 144 |
| m = 1, measured | 0.579 ± 0.05 | 2.13 ± 0.2 | 12.2 ± 1 | 110 ± 10 |

- The last m = 1 point is 3σ low. Sums over a few sprinklings miss rare large values, but we have not shown that this is the reason.
- The true average field falls off normally. Only the noise grows.

**4D, link sums.** Theory is leading order in the link weight.

| | τ = 6.5 | 12.5 | 18.5 |
| --- | --- | --- | --- |
| m²ℓ² = 1, theory | 0.028 | 0.053 | 0.22 |
| m²ℓ² = 1, measured | 0.029 ± 0.002 | 0.060 ± 0.006 | 0.25 ± 0.04 |
| m²ℓ² = 4, theory | 1.26 | 72 | 5,260 |
| m²ℓ² = 4, measured | 1.42 ± 0.06 | 82 ± 10 | 5,240 ± 1,000 |

**A second, smaller problem in 4D.** At finite density even the *averaged* 4D massive propagator has a growing mode, at rate (√6/4) m³ℓ² for small m (from the expansion of the link transform; the root found directly agrees to 3% at m²ℓ² = 0.01). It beats the noise only above m²ℓ² ≈ 0.04. So the 4D runs above mix both effects, and the clean test of the noise alone is the 2D one. Johnston claims agreement in 4D only in the infinite density limit, so this does not contradict him.

**What it would mean.** With claim E, a free scalar with the electron's mass on one Planck-density sprinkling has point values whose noise e-folds every 4 minutes. Blurred over one Compton length, noise equals signal after about 5 hours. This is for a classical scalar, not a real electron. Johnston's thesis ([1010.5514](https://arxiv.org/abs/1010.5514)) lists the variance of these propagators as an open question, and he reports small fluctuations at m²ℓ² ≪ 1 in small volumes. That fits: the growth needs a time of about 1/(m²ℓ).

## 4. Smooth data, blurring, and a finite universe

**Smooth data grows too.** PROVED for compact smooth sources (no rate given). Simulated with a homogeneous smooth pulse, 6 runs of 40,000 elements, volume-only, nothing fitted:

| t | 4.5 | 6.5 | 8.5 | 10.5 | 11.5 |
| --- | --- | --- | --- | --- | --- |
| ε = 0.3 theory | 3.50 | 7.75 | 17.1 | 37.5 | 55.2 |
| ε = 0.3 measured | 3.51 ± 0.02 | 7.82 ± 0.06 | 16.8 ± 0.2 | 37.0 ± 1 | 53.6 ± 1 |
| ε = 0.1 theory | 1.30 | 1.87 | 2.74 | 4.03 | 4.87 |
| ε = 0.1 measured | 1.30 ± 0.01 | 1.88 ± 0.02 | 2.71 ± 0.02 | 4.11 ± 0.1 | 5.08 ± 0.2 |

The average stays flat, at about −2.1 and −1.2. The full operator grows faster (979 and 12.5 at t = 10.5).

**Typical elements.** Kurtosis is near 3 and typical/rms is near 0.52 for ε ≤ 0.3. Those are the Gaussian values, and they hold while the rms grows a thousandfold. For the sharp operator the kurtosis is 19 to 60, so spikes matter there. *What blocks a proof:* we need the fourth moment to stay within a constant times the square of the second. That should hold at weak noise, because two histories rarely meet again, but we have not proved it.

**A finite age.** To leading order at weak noise, ⟨φ²⟩ obeys a wave equation with a negative mass squared: (∂_t² − ∇²)S = σ₀²S, with σ₀ = 2.58√ε/ℓ_k.

- For a field of age T, S = S₀ cosh(σ₀T). The relative rms noise starts as σ₀T/√2. Growth is only exponential once σ₀T > 1.
- **So the infinite boost volume is cut off by age, but the rate is not changed.** The dominant step has length about c/σ₀. A younger or smaller region has not yet reached the growing stage.
- A travelling packet spreads, which costs only powers of time.
- In an expanding universe a rough calculation gives ∫σ₀dt = σ₀ × age in the exponent, with only the prefactor changed. CONJECTURE, not derived carefully.

**The length bound, redone** (age 13.8 billion years, ℓ = Planck length, assuming B's bound is the true rate):

| Criterion | Smallest ℓ_k |
| --- | --- |
| One e-fold in the age (earlier report) | 3.5 × 10⁻¹⁵ m |
| Point values: noise equals signal | 4.1 × 10⁻¹⁵ m |
| Blurred over 10⁻¹⁵ m to 1 m: noise equals signal | 0.9 to 1.0 × 10⁻¹⁵ m |

Blurring starts the noise variance 10⁻⁴¹ (10⁻¹⁵ m) to 10⁻⁵⁶ (1 m) of the signal, but the bound moves only by a factor of 4. **An honest figure for measurable fields is 10⁻¹⁵ m.**

**How far this trusts Lorentz invariance.** At ℓ_k = 3.5 × 10⁻¹⁵ m the dominant steps have boosts of about 10⁴⁰, and they sit about 10⁻⁵⁵ m from the light cone. That is far below the Planck length and far beyond any boost ever tested. If exact invariance fails before then, the growth at these ℓ_k stops. So the bound is really about "exact Lorentz invariance at all boosts", not about sprinklings in the lab. Real gravity also bends the light cone, and we ignored that.

## 5. What this does and does not say

- **It says:** a linear equation on a sprinkling can't be Lorentz invariant, retarded, local (in the sense of Theorem A) and free of mean-square growth, all at once. "Local" here is a definition we chose. The mean square is averaged over sprinklings, and growth of a typical element isn't proved.
- **It does not say** that matter on causal sets is impossible. The average over sprinklings is fine. A sum over causal sets might cancel the noise. Kernels defined directly do not grow.
- The price of the direct route is that interactions, masses and backgrounds cannot be added in the usual way, by repeating a local term. Free fields survive easily. **Whether an interacting theory can is the open question this points to.**

## Prior work

**PARTLY KNOWN.** [Kaneko](https://doi.org/10.5281/zenodo.23091783) (2 October 2026, not peer reviewed) saw operators with a stable average grow on single sprinklings, and asked for the mechanism and rate. In 1+1 dimensions, growth at every noise strength is a theorem for a close cousin ([Balan and Ndongo](https://arxiv.org/abs/1505.04167)). Collapse models already use the idea that boosts give noise infinite room ([Pearle](https://arxiv.org/abs/1412.6723), [Myrvold](https://arxiv.org/abs/1709.03219)). We found no earlier example of the general theorem. The full search is in [PRIOR-WORK.md](../../PRIOR-WORK.md).


Opened: 0806.3083 (section 3.3 on fluctuations), 1010.5514 (sections 3.8 and 4.7, and its open questions), 1411.2614 (conclusions: variance "a difficult question to address analytically"), 1701.07212 (conclusions: "we have not analysed the fluctuations"), 2604.24812, 2506.18745, 2307.08864 (searched for variance only), 0909.3205 (Theorem 1.1), gr-qc/0605006. Four web searches on 26 and 27 December 2026. We found no earlier example of this growth theorem, or of growth in the massive propagators. That is a light search, and it should be repeated before anyone relies on it.

## Weakest steps, for a referee

1. `PROOF.md` Step 3, the case m = 1, where p or q is close to zero or close to the light cone. Then Step 2's claim that every chain falls into regions.
2. Theorem B's scaling with ε, and swapping the limits.
3. The rate 0.127 m²ℓ is leading order. The 4D runs are at masses where the averaged growing mode is also present.
4. The expanding-universe and blurring estimates are one-line calculations.

## Files

| File | What it does |
| --- | --- |
| `PROOF.md` | Theorems A and B, Proposition C |
| `lemma.py`, `.out` | Key step, two methods |
| `field.c`, `ops.py`, `data/` | Solver (adapted from `../solve/sprinkle.c`) and binned runs |
| `predict.py`, `.out` | Predictions against 4D runs |
| `mass2d.py`, `.out`; `expL.py`, `.out` | 2D massive fields and exp(L) |
| `lengths.py`, `.out` | Averaged pole, times and length bounds |

Build: `gcc -O3 -march=native field.c -lm` (needs AVX-512). Runs: `field 4 25000 SEED data/tip.ops -` and `field 4 40000 SEED data/cone.ops - 5`, seeds 1 to 6.

Small correction to `../solve/renewal.py`: its smoothing shifts the curve by half a grid step (0.01 ℓ_k). That does not change its conclusions.
