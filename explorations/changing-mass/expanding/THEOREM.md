# In two dimensions, only the noisy rule is exactly right on every curved web

> **Corrected after refereeing, 29 December 2026.** [The referee](../referee-4/REPORT.md) checked every step. Both theorems hold. Four things below are wrong or need care, and the text is kept as it was:
>
> 1. **FALSE:** "This one does need bumps finer than the web" (Theorem 2). Bumps as smooth and gentle as you like are enough.
> 2. **FALSE:** "For a blurred source and detector the bound is finite." There's still no exact rule with a finite mean square.
> 3. **"Exact" does nearly all the work.** Near flat space it means right to every order in the bumps. A small error in the average is the main way out.
> 4. **Uniqueness is textbook statistics.** What's added is that in 2D a change of geometry is a change of density, and that the one exact rule is the noisy one.
>
> [The search](../search/PRIOR-WORK-CURVED.md) found no earlier use on causal sets.

*29 December 2026. Written by the agent that found it. **Nobody else has checked it**, and no full search has been done. Notation is from [THEOREMS.md](../check-repairs/THEOREMS.md). Random (Poisson) webs only.*

## Setting

- Fix two events y ≺ x in 2D. In light-cone coordinates every 2D spacetime of simple shape has volume element a²du dv, for some positive function a². The causal order is the flat one, whatever a² is.
- A web has density ρ per unit of proper volume. So in the coordinates it's a Poisson web of density ρa².
- One constant mass m. The wave solves the flat equation with mass squared m²a². So G_a = ½Σ_k(−m²/2)^k (volume of k-chains between y and x, measured with a²du dv).
- **Data rule:** K is any function of the positions of the web points between y and x, of ρ, m, y and x, and of separate random numbers. Order-only rules are a special case.
- **Step-by-step rule:** S = ½Σ_k(−m²/2ρ)^k C_k, with C_k the number of k-chains. Mecke's formula gives E_aS = G_a for every a. This is Johnston's rule, and [X, Dowker and Surya](https://arxiv.org/abs/1701.07212), section 3.1, propose it for every such spacetime. **KNOWN**, as an argument they call formal.

## Theorem 1. The exact rule is unique. PROVED (one author, unchecked)

> Fix a background a₀ and any δ > 0. Let K be a data rule with E_{a₀}K² finite, and with E_aK = G_a for every a² = a₀²(1+ψ), where ψ is smooth, is zero near y and x, and has |ψ| ≤ δ. Then, averaged over its own random numbers, **K = S on almost every web**. So
>
> E_{a₀}K² ≥ E_{a₀}S² = W, where W = G² + (m⁴/ρ)∫G²W dV.

*Proof.* Let F be K − S, averaged over the extra random numbers. S has a finite mean square, so F has too. E_aF = 0 for every allowed a. Write P₀ for the law of the web with a₀ and M for the measure ρa₀²du dv. The law with a₀²(1+ψ) has density

L_ψ = exp(−∫ψ dM) Π_z(1+ψ(z))

with respect to P₀. So E₀[F L_ψ] = 0 for every smooth ψ allowed.

If bounded ψ_n → ψ in L²(M), then L_{ψ_n} → L_ψ in L²(P₀), because E₀[L_ψL_χ] = exp∫ψχ dM. So E₀[F L_ψ] = 0 also when ψ is a step function: a constant t_c, with |t_c| < δ, on each cell c of a partition. Then E₀[F Π_c(1+t_c)^{n_c}] = 0, with n_c the number of points in c. That's a power series in the t_c that vanishes near 0, so E₀[F | all the n_c] = 0. Refine the partition. The counts fix the web in the limit, so F = 0 almost surely.

E₀K² ≥ E₀S² follows by averaging over the extra random numbers. For E₀S², take two chains from y to x. Between shared points they're independent, and each averages to G. Summing over the shared points gives W. ∎

*Credit.* This is the statistical fact that a Poisson family with free density is "complete", so an unbiased estimate is unique. The tool is the L² theory of Poisson webs ([Last and Penrose](https://arxiv.org/abs/0909.3205)). We found no earlier use on causal sets in two quick searches. **That isn't a full search.**

**What it gives.**

- **No quiet rule is exact on all nearly flat webs.** At a₀ = 1, W is the function in [Theorem C](../check-repairs/THEOREMS.md) with λ = m⁴/ρ. It grows like e^{κτ}/√τ, with **κ√(κ²+4m²) = m⁴/2ρ**, while the signal stays below ½.
- **The noise is there in flat space itself.** It isn't an average over odd universes.
- **Being told the background doesn't help.** K may know a₀ and every coordinate. What costs it is having to be right for its neighbours too.
- **The quiet rule ½L_N(m²/2ρ) was quiet because it was told that space is flat.** By Theorem 1 it must be wrong on average on some curved web as near to flat as you like.
- **The bumps needn't be finer than the web.** Theorem C needed flicker below the spacing. This doesn't: a bump over many spacings changes the count, so the web does see it, and the bound is the same. By the same proof, for bumps built only from a fixed partition into cells, E₀K² ≥ E₀[E₀(S | counts)²]. That's close to W when the cells are much smaller than 1/m (NUMERICAL support below; no bound worked out).

## Why it's true, in words

The points of a random web bunch up by chance. Extra points in a patch look the same as extra volume in that patch. A rule that must answer correctly when the volume is real has to answer when it's chance. **The step-by-step noise is the true wave's answer to chance bunching, read as real curvature.**

**Check. NUMERICAL** ([flicker.py](flicker.py), [flicker.txt](flicker.txt)). We solved the ordinary wave equation, with no web, while a² flickered at random by ±A in cells of area v. The claim is that its mean square equals the step-by-step rule's on a web of density 1/(A²v).

| Mass, time, density | Exact W | Web | Flickering geometry: 100, 200, 400 cells across |
| --- | --- | --- | --- |
| 3, 4, 20 | 0.1928 | 0.192 | 0.186(3), 0.187(3), 0.193(2) |
| 3, 4, 100 | 0.0639 | 0.0641 | 0.0643(7), 0.0643(7), 0.0640(5) |
| 3, 8, 20 | 0.3248 | 0.329 | 0.294(5), 0.305(5), 0.311(4), still rising |

The last row hasn't converged. The first version of this check also let a cell's flicker act twice inside the same cell, which the theorem's limit doesn't allow. It came out 3% low in the middle row, and that's how we found the slip.

## Theorem 2. Four dimensions: no exact rule between two points. PROVED (one author, unchecked)

> Take a scalar with conformal coupling and mass m > 0, and two timelike events y ≺ x. No data rule with a finite mean square on the flat web is exactly right on average for every smooth metric a²η with a = 1 near y and x and |a⁴ − 1| ≤ δ.

*Proof.* Suppose K is one. Let a⁴ = 1 + ψ. Then |E_ψK − E₀K| = |E₀[K(L_ψ − 1)]| ≤ ‖K‖(e^{ρ∫ψ²} − 1)^{1/2}. Let S be the 2-sphere where the light cones of y and x meet. Take ψ = δψ_w, a smooth bump equal to δ on S and zero further than w from it. As w → 0, ∫ψ² → 0, so E_ψK → E₀K. The wave is the flat one with mass squared m²√(1+ψ). By the proof of H2 in [THEOREMS.md](../check-repairs/THEOREMS.md), it changes by −m²(√(1+δ) − 1)/8π in the limit, which isn't zero. Contradiction. ∎

This one does need bumps finer than the web. For a blurred source and detector the bound is finite, and we haven't worked it out.

## What these don't say

- **They aren't about our universe's smooth expansion.** A rule that only has to be right for a few smooth universes escapes. The kernel for de Sitter space in [REPORT.md](REPORT.md) does.
- **They're about exact averages.** A small error allowed in the average lets a rule out. How much error is needed isn't worked out.
- **They aren't a no-go for all grainy spacetimes.** They cover one Poisson web, with density fixed by volume.

## What would break them

1. An error in the step from smooth ψ to step functions.
2. A rule whose mean square is infinite in flat space, which Theorem 1 doesn't cover.
3. An earlier paper. Look for "complete statistic", "minimum-variance unbiased" and "Poisson functional" next to causal sets, path sums or random media.
