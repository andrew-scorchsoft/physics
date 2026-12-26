# Second referee: claims 5 to 9

26 December 2026. AI referee, not the author. No specialist has read this.

Part A was saved before I opened the authors' README, LOG, scripts, `window.csv` or `REFEREE.md`. Part B compares.
My code is `scripts/referee2_floor.py` and `scripts/referee2_checks.py`. Neither imports the authors' code. I also ran `verify.py` in a copy, and it passes.

## Part A. My own answers, from the source papers only (26 December 2026)

Script: `scripts/referee2_floor.py`.

- **Cluster and flight.** 172 kDa, 160 m/s, 133 nm gratings 0.983 m apart (2507.21211 and its SI). Radius 4.1 nm, flight 12.3 ms,
  Talbot length 1.22 m, path separation rising to 107 nm and back. The mean over the flight of (1 - overlap) for an 8 nm ball is 0.97.
- **Allowed loss.** Putting the experiment's 5% quantile (2.84e15 s at 10 nm) through its own formula gives an exponent of 0.338.
- **Action's rate.** 2605.05375v2 gives exp(-I) with I = 8 pi^2 (G^2/c^3) (alpha - beta) * integral dt d^3x (Delta rho)^2. No hbar.
  Positivity gives alpha - beta >= 2 alpha/3 (transverse) or >= 3 alpha/4 (full), so a coherence limit bounds alpha whatever beta is.
- **Ceiling.** Their formula with Omega <= 7.5e-10 (index 3, uniform, 2608.23477) gives 1/alpha <= 2.4e-67; log-uniform 8.5e-68.
  My own derivation (undamped source over a standard expansion history) gives 11.3 pi^2 where they have 12 pi^2. Agrees to 6%.
- **Ceiling/floor (beta = alpha/4, uniform).** Nuclei 5e-18. Nuclei blurred by 15.7 pm 5e-6. Smooth ball 1/780 (1/700 at beta = alpha/3).
- **2025 rule.** V = (133 nm)^3 as printed: 1.5. With the action's factors and no atom-number factor: 9.9 (3.4 log-uniform).
- **Where the packet volume comes from.** 2203.01982, "Decoherence rate example", replaces the operator m(x) by "m_L(x) ~ <L|m(x)|L>".
  Their own exact expression one subsection earlier, with <L|m(y)m(x)|L>, does not have that dependence for a local kernel.
- **Running.** 1/alpha is the loop-counting parameter of the pure gravity sector. At 1e-67 a one-loop change over 35 e-folds is about 1e-66.


## Part B. Verdicts

| Claim as put to me | Verdict | My numbers |
| --- | --- | --- |
| 1. Ratios for each reading | **Holds with fixes** | Nuclei 6 x 10^-18, blurred 6 x 10^-6, ball 1/700 to 1/780, 2024 rule 1.2 to 1.7 x 10^-8, 2022 volume 1/27, 2025 with the action's factors 10. 2025 as printed: **1.5 to 6**, not 2.1. |
| 2. No wave-packet volume from the action | **Holds** for a slow rigid body | Exact, one line. The authors' own 2026 paper uses the same operator. |
| 3. Blur of 1 to 39 micrometres survives | **Holds with fixes** | 1 micrometre is right given XENONnT and white noise. 39 is for one shape of blur only. |
| 4. 1 MDa at 25 m/s shuts every row by 20 | **Holds** | 21 for the weakest row, uniform prior. |
| 5. Negative phantom dust | **Holds with fixes** | 5/alpha - 1/[2(alpha - 3 beta)], sign change at 3 alpha/10. Proved for a momentum-noise model, not from the full action. |
| 6. Weakest point is equal noise at all scales | **Holds** | One-loop change about 10^-66. |

**The fairest one-sentence statement.** "If the noise in the two-constant local theory is as strong at nanometres as at LIGO's wavelengths, the 2025 sodium interference and LIGO's limit contradict each other by a factor of at least about 700 (uniform prior) wherever the mass sits inside the cluster, and the published window survives only through a wave-packet volume that we can't derive from the action."

## Problems I found

### 1. The first three rows don't all follow the action (must fix)

The README says "The first three rows follow the action." Only the first does. Row 2 averages each nucleus over its own vibration and then squares. Claim 7 says, rightly, that this step isn't allowed.
The noise is white in time, so there's no averaging over the vibration either. In my small test the exact loss rate is 7.98 with or without vibration, against 0.93 for the averaged density.

**This makes the authors' case stronger, not weaker.** Row 3 is better than a "stand-in". By the Cauchy-Schwarz inequality the integral of density squared is at least M^2/V for any mass M inside volume V. The branches are clear of each other for 92% of the flight. So the ball is the least decoherence any placement of the mass inside the cluster can give. That needs no choice about nuclei, and it should be the headline.

### 2. The "as printed" row isn't as printed (must fix)

`as_printed()` multiplies the footnote's formula by 2/3. The footnote has no such factor. It also reads the footnote's D2 as the wave noise 1/alpha.

- Literally, with D2 = 1/alpha: 1.5 left (uniform), short by 1.9 (log-uniform).
- With D2 as the scalar noise, as in the "Summary of bounds" table of 2605.05375v2, whose ceiling is four times higher: 6 left (uniform), and **2.1 left (log-uniform)**.

So "shut by 1.3 with a log-uniform prior" isn't safe. 2605.05375v2 uses the coherence limit both ways, in its text for tensor noise and in its table for scalar noise.

### 3. One passage is unfair to the authors (must fix)

The README says the "earlier choice looks realistic for this experiment", because the longitudinal coherence length is 160 to 350 fm.
The footnote of 2511.10738 objects to V = d^2 r with r about 10^-15 m, a nucleus. Holding a 172 kDa cluster to 1 fm would spread its speed by at least 185 m/s, more than the beam's own 160 m/s. It would ruin the fringes. **Their objection to the 2024 rule is right.**
What the coherence length does show is that localising the packet to the cluster's own 8 nm would do no harm. That supports the 2022 volume, not the 2024 one.

### 4. Quotes that are missing, in both directions

- **2611.38148v1** (Braccini, Panella, Serafini, Bose, Oppenheim), "The entanglement condition", sets the mass density to M times the sum of rho_g(x - X_i), with X_i the centre-of-mass operators. That is the README's claim 7 set-up, with no packet volume. This is the best evidence for claim 7 and the kindest way to put it.
- **2402.17844v3**, "Implications for testing the quantum nature of spacetime": localising to nucleons "would not in principle effect the experiment and would improve the bound to match the upper bound coming from precision gravity measurements." So the authors knew in 2024 that this choice shuts a window, against Pathfinder.
- **2203.01982**, "Decoherence rate example": the volume enters where "m_L(x) ~ <L|m(x)|L>" replaces an operator with its average. Name this step.

### 5. Claim 5's scope

The arithmetic is right (own derivation, plus a random-matrix check at five values of beta). But the action of 2605.05375 also gives weight to violations of the energy constraint itself. The calculation leaves that out. So it's a theorem about noise added to the momentum equation, with that kernel's strengths, not a prediction of the theory.

### 6. The blur's upper end

39 micrometres is a Yukawa length for a blur whose square is 1/(1 + k^2 l^2). 2611.38148 says that turning those limits into a blur length "requires a separate analysis", and quotes 1.7 mm from another experiment. Give the shape and say the number moves with it.

## Attacks that failed

| Attack | Result |
| --- | --- |
| (a) The state is delocalised, so its mass is spread | The multiplier depends only on the two positions. It acts the same on every state, pure or mixed. |
| (a) Renormalise the mass density | A pointlike particle's own term is infinite and must be cut off. Any cut-off that keeps the noise positive changes the interaction at that length for every state. That's blurring or running, both listed. It can't depend on the packet. |
| (a) A different meaning of "rate" | The 2022 paper's general formula has the average of m squared. For local noise it doesn't depend on the packet either. |
| (b) Talbot-Lau geometry and thermal beams | The fringe comes only from path pairs a set distance apart, up to 107 nm. A mixed beam changes nothing. The mean over the flight is 0.97. |
| (b) The 0.34 | I get 0.338 from the experiment's formula. |
| (c) Does mass decoherence bound tensor noise? | Yes, within the two-constant family. alpha - beta is at least 2 alpha/3. Integrating out the potentials only adds loss, and that extra part is negligible here. |
| (d) LIGO's number | Spectrum f^3, limits 7.5 and 2.6 x 10^-10 at 25 Hz. My prefactor over cosmic history is 11.3 pi^2, against 12 pi^2 published. |
| (d) Does local noise dodge cross-correlation? | No. Travelling waves have built up over the age of the universe. The non-travelling part is smaller by about 10^20. The waves are isotropic, unpolarised and steady over a run. The scalar waves also add a little. I estimated that part and didn't calculate it. |
| (e) Running | Fair for one loop, since 1/alpha is the expansion parameter. It doesn't cover loops of matter through the T^2 term, or non-perturbative effects. The authors expect noise to **grow** at short distances, which is the direction that would save the theory. It needs a factor of 700. |

## Required fixes, with wording

1. Under the table: "Only the first row follows the action exactly. The second averages over each nucleus's vibration, which the action doesn't do. The third is the least decoherence possible for any mass kept inside the cluster (Cauchy-Schwarz)."
2. Row 6: "2511.10738's formula as printed: a factor of 1.5 to 6 left with the uniform prior, and between short by 1.9 and 2.1 left with the log-uniform one, depending on whether its D2 means the tensor or the scalar noise." Drop "shut by 1.3".
3. Replace the longitudinal-coherence paragraph: "Their objection to the 2024 choice is right: holding a cluster to the size of a nucleus would spread its speed by more than 180 m/s. But the experiment's coherence length of 160 to 350 femtometres shows that holding it to its own size, 8 nm, would do no harm."
4. Claim 7, add: "The authors' own 2611.38148 treats rigid bodies this way, with the mass density fixed around the centre-of-mass operator and no packet volume."
5. Claim 5, add: "This is for noise added to the momentum equation. The full action also weights violations of the energy constraint, which we haven't included."
6. Claim 9: "about 39 micrometres for a blur of the form 1/(1 + k^2 l^2); other shapes give other numbers", and "survives the limits we checked".
7. Running: "at one loop, in the gravity sector".
8. Headline: say "if the noise is equally strong at every scale" in the same sentence as "crossed".

## Earlier work

- **2603.29230v2**, "Experimental constraints": when the constraints "are naively combined, one finds that the original Oppenheim et al. model is observationally excluded". The README credits this properly. The idea is KNOWN.
- **2611.38148v1**, "Other relevant experiments": names the sodium experiment and sets it aside, because "it lies outside our two-branch approximation".
- **2605.05375v2** and **2511.10738v1**: window from the 2011 molecules. Neither uses the sodium clusters.
- **I found no one who has combined the sodium experiment with LIGO for this theory.** Searched 26 December 2026: arXiv listings (five queries), three web searches, and Semantic Scholar's citing papers for 2203.01982 (first 100 only), 2402.17844, 2511.10738, 2603.29230, 2605.05375 and the journal version of the sodium paper (67 papers, by title and abstract). I searched the text of 2612.39828, 2612.23035, 2612.11627 and 2611.26659 and found nothing relevant.

## Worth a paper?

**Yes, a short note, built on the ball bound** (fix 1), the 2026 paper's own rigid-body operator, and the condition about scale. Leave out the phantom dust and the blur window. A specialist should read it first, and it would be fair to let the authors see it before it's posted.

**One thing to try.** The same paper shows fringes with contrast 0.66 for 0.4 to 1.0 MDa clusters at 160 m/s. Extra decoherence would blur those too, whether or not they count as quantum. The path separation is smaller (18 nm at 1 MDa), so it needs its own calculation.

**What would change my mind.** A derivation of a state-dependent rate from a linear map (I think that's impossible), or a calculation showing 1/alpha growing by about 700 between LIGO's wavelengths and 100 nm.
