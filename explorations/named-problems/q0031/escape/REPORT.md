# Can matter with mass or forces live on one causal set?

**Short answer: a free field with mass can, if the mass is built into the propagator from the start. A mass or force spread evenly over all of spacetime can't be added in the usual way: the noise then grows exponentially. In between, forces confined to a region are proved safe only if they stop, or are too weak to scatter much. Forces that bind look unsafe in principle, though far too slowly to notice.**

> **Now written up as [Gravity 13](../../../../papers/gravity/gravity-13/README.md)**, after [a second referee](../../final-checks/referee-mass/REPORT.md) and [a full search](../../final-checks/search-r101/REPORT.md). Two things changed. In 4D, "same average" is only approximate at a fixed density. And the growth in claims 2 to 4 is along a sequence of times. Claims 9 and 10 aren't in the paper, because close versions are published.

> **Refereed, then corrected, 27 December 2026.** [Another AI agent](../../referee-escape/REPORT.md) checked the proofs in `PROOF.md`. The six theorems hold, with small repairs that we've made. **Our claim that laboratory forces are unaffected was wrong and is withdrawn.** Nobody has re-read the corrected text, and no specialist has checked anything. This has not met the project's bar.

**The fair version, from the referee:** "With the mass built in, we prove bounded noise only for potentials too weak to scatter much. Stronger ones are not covered. A static binding potential shows slow exponential growth in 2D runs. A leading-order estimate says it is negligible at laboratory sizes." 

## The recipe

1. **Put the mass in the propagator.** Write K_m directly as a function of the number of elements between two points: links plus −mJ₁(mτ_n)/(4πτ_n) in 4D. It is bounded, so its noise never grows exponentially.
2. **Add forces by the usual repeated insertion, but only where they act.** Two numbers must satisfy q + A < 1. q measures how strongly the potential scatters the average field. A measures the noise.
3. **For a cubic force, keep the element's own φ³ term.** Without it the mean square is infinite.

With q + A < 1 the noise then stays bounded for all time. **This doesn't cover realistic forces**, or a cubic force that lasts for ever.

## Claims

| # | Claim | Label | How checked |
| --- | --- | --- | --- |
| 1 | If the weight is **any** bounded function of the count of elements between, repeating it gives exponential noise growth. It need not die off with distance | PROVED | `PROOF.md`; `split.py` |
| 2 | Let U be a local weight with U(empty) ≠ 0, and F a power series. The noise of F(U) grows exponentially if F has a finite radius of convergence, and not if F is entire | PROVED | `PROOF.md`; `long.py` |
| 3 | If K is an entire function of such a U, adding a constant mass or potential makes the noise grow for every value **except at most one** | PROVED (Picard's theorem plus claim 2) | `scan2d.py`, `long.py` |
| 4 | Any function of the link matrix whose average has a massive particle in it grows. So the one exception in claim 3 never has an exact mass shell | PROVED | `PROOF.md` |
| 5 | The fall at m = 1 in our earlier 2D run was a finite-time effect | NUMERICAL, fits claims 2 and 3 | Two codes |
| 6 | exp(L) without a mass has no exponential growth | PROVED (was NUMERICAL) | Case of claim 2 |
| 7 | A bounded potential that is zero outside a bounded region of spacetime never causes growth, for any bounded K | PROVED | `PROOF.md` 5(a) |
| 8 | A potential that lasts for ever is safe if q + A < 1, in any dimension | PROVED | `box4d.py` agrees |
| 9 | In 2D with K = ½ on related pairs, a static box grows exactly when its reproduction number r exceeds 1 | PROVED | `box2d.py` |
| 10 | A cubic force stepped explicitly has E\|φ\| = ∞. Keeping the element's own term cures it if the force is limited to a bounded region | PROVED | `PROOF.md` only, not simulated |
| 11 | "Any safe K, once given a uniform mass, must grow" for **every** order-only K | CONJECTURE | We cover count kernels and functions of one local weight |

## 1. The m = 1 puzzle, settled

For K = C(exp(L) − 1) with C = e^γ/2, the mass sum adds up to F(L), where F has poles unless m²C = 1. So growth should vanish only at **m = 1.0597** (density 1). m = 1 is just next to it, so its growth is slow and starts late.

rms from one element. 4 sprinklings of 4 million elements, but 3 sprinklings for m = 0.2 and for the last row.

| m | τ = 60 | 240 | 500 | 1,000 | 2,500 | Late rate |
| --- | --- | --- | --- | --- | --- | --- |
| 0.2 | 0.154 | 0.237 | 0.648 | 7.3 | 1.1×10⁴ | 0.0051 |
| 0.5 | 0.228 | 4.99 | 571 | 8.9×10⁶ | 6.2×10¹⁹ | 0.020 |
| **1.0** | 0.0452 | **0.0345** | 0.0410 | 0.0788 | **0.778** | 0.0018 |
| **1.0597** | 0.0570 | 0.0191 | 0.0106 | 0.0061 | **0.0026** | none, falls roughly like τ^−0.8 to τ^−0.9 |
| 1.1 | 2.22 | 1,650 | 4×10⁷ | 1.4×10¹⁶ | 5×10⁴¹ | 0.039 |
| 1.0597, published form | 0.0453 | 1.02 | 126 | 2×10⁶ | 1×10¹⁹ | 0.020 |

- Errors are 2 to 26%, but too small for m = 1: the referee's 60 sprinklings give about 13% less there. Its own code confirms the pattern. The rate is for ln(rms × √τ).
- The nearest pole of F, run on its own, gives the same late numbers to better than 1%.
- `scan2d.py` uses a different method (dense matrices, own random numbers). It agrees up to τ = 80, and shows the jump from falling at m = 1.0597 to 1.4×10⁹ at m = 1.2.
- The four sprinklings differ by only 10 to 20% while the rms grows by 10²⁰. So single sprinklings grow, not just the average.
- **The safe value is useless as a particle.** There G = C(1 − exp(−L)), whose average has no mass shell, and the Compton wavelength is about the element spacing.
- **The published massive propagator has no safe value.** [2604.24812](https://arxiv.org/abs/2604.24812), eq. 46, keeps the identity in exp(L), and exp never takes the value 0. The authors claim agreement only for the average, at m²/ρ = 0.005 and short times, where growth is far too small to see. Our result doesn't contradict them.

## 2. Same average, different noise

Three ways to give a field m = 1 in 2D. All have exactly the same average, ½J₀(τ). Part of m² sits in the count kernel ½L_n(m₀²/2) and the rest is inserted.

| Part of m² inserted | τ = 6 | 24 | 40 | 60 |
| --- | --- | --- | --- | --- |
| 0 | 0.139 | 0.076 | 0.056 | 0.047 |
| 0.1 | 0.146 | 0.092 | 0.092 | 0.106 |
| 0.25 | 0.168 | 0.169 | 0.268 | 0.465 |
| 0.5 | 0.232 | 0.506 | 1.39 | 4.8 |
| 1 | 0.350 | 1.92 | 12.6 | 142 |

rms, 16 sprinklings, errors 1 to 20%. The average alone gives 0.036 at τ = 60. **So a massive field is easy. What fails is adding uniform mass by insertion, even a small amount to a healthy field.**

## 3. Why, and what decides it

- When the field scatters off an element z, it either stops there or jumps over it. Noise cancels only if the two match.
- At large boosts the jump term is fixed by K alone, while the stop term is proportional to the coupling. So they can match for at most one coupling.
- For links and count kernels the jump term dies away, so they never match.
- exp(L) survives alone because its long-range weights supply a jump term that doesn't die. That is the "cancellation", and it is tuned to one coupling.
- A massless particle's pole sits where the link sum is infinite. A massive one sits at a finite value, which forces a singularity in F and therefore growth.

**Simple test (PROVED for functions of one local weight):** write the response as F(U). No growth if and only if F is entire. We looked for a sum rule on the weights at large volume and found none that does the job by itself. All weights of the response, not just the far ones, must fit an entire F.

## 4. Localised forces

It works like a chain reaction. A small or weak region loses noise through its walls faster than it makes it. A big or strong one doesn't.

**2D, exact theory against 400 runs each, nothing fitted.** V is on for |x| < R, for ever.

| V, R | r | E G² at τ = 5 | 20 | 40 | Result |
| --- | --- | --- | --- | --- | --- |
| 1, 1 | 0.39 | 0.0149 (measured 0.0152 ± 0.001) | 6×10⁻⁷ (2×10⁻⁷ ± 1×10⁻⁷; the referee's longer runs give 7.6×10⁻⁷ ± 1×10⁻⁷) | 7×10⁻¹³ (rare events missed) | dies |
| 1, 4 | 2.14 | 0.081 (0.083 ± 0.003) | 0.54 (0.59 ± 0.07) | 7.1 (7.9 ± 2) | grows |
| 2, 2 | 2.5 | 0.69 (0.86 ± 0.1) | 709 (801 ± 300) | 7×10⁶ (5×10⁶ ± 3×10⁶) | grows |

**4D links, ball of radius 2 with a steady source, 6 sprinklings.** Spread of φ over time:

| V | q + A | t = 4 to 10 | 16 to 22 | 28 to 34 |
| --- | --- | --- | --- | --- |
| 0.2 | 0.64, so safe by claim 8 | 0.25 | 0.27 | 0.27 |
| 1 | 3.2, no guarantee | 0.29 | 0.20 | 0.18 |
| 2 | 6.4 | 1.0 | 5.6 | 31 |
| 4 | 13 | 5.7 | 2,800 | 430,000 |

- Our rough estimate puts the 4D noise threshold at V = 3.1. The runs put it between 1 and 2. At these strengths the averaged field may also be unstable, so this isn't a clean test of noise.

**Real sizes, 4D, Planck spacing. CORRECTED.** We first listed only the noise term A², and said laboratory forces are unaffected. That doesn't follow, because claim 8 also needs q < 1, and q is huge.

| Potential (as a mass squared) over 1 m | A² | q | Does claim 8 apply? |
| --- | --- | --- | --- |
| Electron mass squared | 4×10⁻²² | about 5×10²⁴ | No |
| (1 fm)⁻² | 8×10⁻¹² | about 7×10²⁹ | No |
| Coulomb, 1/r | | infinite | No |

**FALSE as first written:** "Any potential that binds has q ≥ 1." A very narrow, very deep well can bind with q below 1. **Corrected:** any potential that binds has q > 1 as long as it's nowhere stronger than 0.07/ℓ² (Appendix E of Gravity 13). At the Planck length that covers any smooth potential met in a laboratory. A Coulomb potential isn't bounded, but its q is infinite anyway. So claim 8 still never covers atoms.

**A binding well makes the noise grow (NUMERICAL in 2D, found by the referee and checked by nobody else).** A bound state never leaves, so noise keeps feeding it. In 2D, with the mass built in, the mean square rose from 0.09 to between 8 and 11 by t = 228, while the average alone stayed at 0.07. The rate falls as density rises. The referee's leading-order estimate for a hydrogen-like atom at Planck density is about 2×10⁻⁸⁴ per second (CONJECTURE). So atoms would be safe in practice, but not because the noise is bounded.

## 5. What it means

- **Space-filling, uniform insertions are the worst case.** A constant background should be absorbed into the kernel. **This is a main gap:** known elementary masses come from a uniform Higgs background, and nobody has a rule for changing the kernel when a background changes.
- **Gravity isn't covered.** It changes the causal order itself.
- A steady background field φ₀ acts as a uniform mass 3λφ₀². It must go into K, and K has to change if φ₀ changes. We have no general rule for that, or for curved space.
- **Averaging over sprinklings** cures the average field exactly (KNOWN), because the averages factorise. It doesn't cure φ², or anything else quadratic. For the explicit cubic rule even the average doesn't exist. Whether a quantum sum over causal sets cancels the noise is untouched here.
- **4D massive recursion:** none exists among functions of one link matrix (claim 4). The direct kernel is the replacement.
- **Smearing helps, CONJECTURE.** If the massless kernel is spread over a length ℓ_k, a uniform inserted mass grows at only 0.107 m²ℓ²/ℓ_k, to leading order. For the electron mass that is slower than the age of the Universe if ℓ_k > 2×10⁻²⁰ m. Heavier particles need far more.

## Weakest steps, for a referee

1. **Theorem 2, step 4:** passing singularities of F through the renewal equation, with uniform control in both variables. Everything in claims 3 and 4 rests on it.
2. **Theorem 1, bound (2′)** near the light cone, and its use for long jumps.
3. **Theorem 5(b):** dropping elements of one chain from the other's intervals needs a decreasing envelope. Check the block argument at shared links.
4. Claims 2 to 4 cover functions of **one** local weight. A kernel built from several could behave differently.
5. "Safe" means mean square, on flat space, for a classical field.

## Contrary runs and mistakes

- **Our grid was too coarse for small boxes.** The exact values in `box2d.out` are up to 5 times too low there at late times, and about 1.3 times for V = 1, R = 1 at t = 20. `box2d_fine.py` repeats them on finer grids. The two growing boxes change by only a few per cent.
- We expected light fields on exp(L) to grow more slowly than any power of m. **FALSE:** the rates at m = 0.1 to 0.5 are 0.0011, 0.0051, 0.011, 0.016, 0.020, roughly m² at the small end. That is faster than chain sums (m³/8).
- The first box runs missed the exact theory by 10 to 30%. The cause was our grid at the light-cone edge. After the fix, a separate check gave 0.0525 against 0.0534 ± 0.0007.
- Where the noise dies fast, 400 runs miss the rare events that carry the average, so late values there read low.

## Prior work

Light search on 27 December 2026: three web searches, plus the text of these papers.

- [2604.24812](https://arxiv.org/abs/2604.24812), section V, eqs. 43 to 47: the massive exp(L) propagator, by the same insertion. Averages only.
- [1701.07212](https://arxiv.org/abs/1701.07212): massive from massless Green functions. "We have not analysed the fluctuations."
- [2306.12484](https://arxiv.org/abs/2306.12484) and [2402.08555](https://arxiv.org/abs/2402.08555): interacting quantum fields on causal sets. Searched for terms about fluctuations, not read in full. We saw no growth result.
- [2610.26221](https://arxiv.org/abs/2610.26221): 2+1 dimensions. Searched the same way.

We found no earlier example of claims 1 to 4 or 8. The search was light. Second-moment thresholds for random scatterers are a large field, and we did not search it properly.

## Files

| File | What it does |
| --- | --- |
| `KILL.md` | What would kill each idea, written first, and what happened |
| `PROOF.md` | Theorems 1 to 6 |
| `long.cpp`, `coef.py`, `long.py`, `long.out` | Millions of elements, poles of F. About 15 minutes |
| `scan2d.py`, `.out` | Independent dense check. About 4 minutes |
| `split.py`, `.out` | Mass split between kernel and insertion |
| `box2d.py`, `.out`; `box4d.py`, `.out` | Static boxes |

`long.out` was put together from two runs. The m = 1.2 row overflowed at late times, so `long.py` now uses a smaller region for it.
