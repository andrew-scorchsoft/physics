# Referee 4: is the noisy rule really the only exact one in two dimensions?

*29 December 2026. One AI reader, asked to break [expanding/THEOREM.md](../expanding/THEOREM.md). I reached the verdicts before opening its report or code. No specialist has checked this. **[MINE]** marks proofs and estimates I added. **Nobody has checked those.** Poisson (random) webs only.*

## Verdict

**I couldn't break Theorem 1 or Theorem 2. Both are PROVED. But "exactly right" is doing nearly all the work, and that makes them matter less for physics than the file suggests.**

| Item | Ruling |
| --- | --- |
| Theorem 1, two dimensions | **HOLDS.** Three small gaps, all filled below. True under weaker conditions than stated |
| Theorem 2, four dimensions | **HOLDS, but it's nearly immediate** |
| "Theorem 2 does need bumps finer than the web" | **FALSE.** Very smooth, very gentle bumps are enough |
| "For a blurred source and detector the bound is finite" (4D) | **FALSE.** With exactness there's still no such rule [MINE] |
| "The step-by-step noise is the true wave's answer to chance bunching" | True only for bunching at all scales. For large scales the formula needs a change (section 3) |
| Noise forced if only large-scale geometry counts | **Closed formula found** [MINE]. It falls roughly as 1/L in 2D |
| Homogeneous universes only | **Exact and nearly quiet is possible**, if the rule is told the time [MINE, PROVED] |
| Is Theorem 1 trivial? | The uniqueness is textbook statistics. The consequence isn't, and it's special to 2D scalars |

## 1. Theorem 1, step by step

| Step | Ruling |
| --- | --- |
| Conformal form, G_a, and that S is right on average on every such web | **Correct**, for bounded a² |
| E₀S² = W, with λ = m⁴/ρ, and its growth | **Correct.** Shared points factorise by Mecke's formula. My own webs give 0.0929(3), 0.1373(7), 0.288(3), 0.0700(7) against 0.0929, 0.1369, 0.2861, 0.0711 |
| Likelihoods converge in L² | **Correct.** The squared distance is e^{∫ψ_n²} − 2e^{∫ψ_nψ} + e^{∫ψ²} |
| Smooth ψ, zero near y and x, to step functions | **Correct.** Such ψ with \|ψ\| ≤ δ are dense in L² among steps with the same limit. Take δ < 1 |
| Vanishing near t = 0 gives zero for each set of counts | **Correct, one line short.** The series is in s_c = 1+t_c. It converges everywhere, so it vanishes at s_c = 0 too, and that's where the coefficients are read off |
| Counts fix the web | **Correct**, by martingale convergence on nested partitions |
| Extra random numbers | **Correct**, if their law doesn't depend on a |
| Finite E₀K² | **Not needed** (below) |

It also covers rules that look at points outside the interval.

**[MINE] A finite average is enough.** Let F = K − S and suppose only that E_a|F| is finite for each allowed a. Fix a smooth bump χ ≥ 0, with t₀χ allowed. Then E₀|F|Π(1+t₀χ) is finite. For smooth ψ with |ψ| ≤ t₀ living where χ ≥ 1, E₀[F L_{tψ}] is analytic for |t| < 1 and zero near 0, so it's zero. Dominated convergence reaches step functions, and the count argument gives E₀[F | web where χ ≥ 1] = 0. Let that region grow. So F = 0. ∎ **So an infinite mean square isn't an escape, and item 2 of "What would break them" can go.**

## 2. How weak can "nearly flat" be?

**[MINE, PROVED] The weakest class of its kind.** Let Ψ be a set of bounded ψ that contains every small enough multiple of every finite combination of its members. Let V be all those combinations, and V̄ its closure in L² of the interval. Let E₀K² be finite and K exact on Ψ. Then

- **K is fixed (K = S) if and only if V is dense in L².**
- In general, E₀K² ≥ E₀K_V², where K_V is the projection of S onto the part of the web's statistics built from V. K_V is itself a data rule and reaches the bound.
- **E_ψK_V = G_{Πψ}** for *every* ψ in L², with Π the projection onto V̄. So K_V gives, on average, exactly the wave in the smoothed geometry.

*Proof.* In the L² theory of Poisson webs, L_ψ = ΣI_n(ψ^{⊗n})/n!, with I_n orthogonal. E₀[F L_{Σt_iψ_i}] is analytic in t and zero near 0. So each part f_n of F is orthogonal to V^{⊗n}. If V̄ is everything, F = 0. If not, some φ is orthogonal to V. Then S + Σφ(z) − mean is also exact on Ψ, so K isn't fixed. The projection of S has the same product with every L_ψ, ψ in V, which gives the rest. ∎

| ψ restricted to | Is K = S still forced? |
| --- | --- |
| Any size, gradient, or curvature bound, or all of them | **Yes.** Only tiny multiples are needed |
| Analytic functions, or polynomials | **Yes.** They're dense |
| **Only wavelengths longer than L, for any L** | **Yes.** If f in L² of the interval is orthogonal to all long waves, its Fourier transform is zero on an open set. It's analytic, so f = 0 |
| In 4D, metrics near a universe that obeys the energy conditions strictly | **The rule is still unique, if one exists.** Small smooth changes keep the conditions |
| Functions of time only, or constant on fixed cells, or any finite list | **No** |

**So the hypothesis is weak in range and very strong in accuracy.** Being exact near flat space means being right to *every* order in the bumps. The long-wavelength row shows it. On a finite patch, long waves can add up to mimic any short bump, at a tiny size. No real test could see that.

**[MINE] Being right to a finite order costs little.** Keep only the first n parts of S. The result is right through order ψⁿ. Its extra noise at large times grows like τ^{n−1}, not exponentially (from the poles in Theorem C2). At first order it levels off at m²/32ρ. So exponential noise needs all orders at once.

## 3. What noise is forced if only wavelengths longer than L count?

Taken literally, all of it (table above). The useful version is: K must be exact when the geometry is smooth at scale L, and may answer as if any geometry were smoothed. That's K_V, and it's the quietest such rule.

**[MINE, PROVED] Closed formula.**

> **E₀K_V² = E|G_ζ(y,x)|²**, where G_ζ is the ordinary wave with mass squared m²(1+ζ), and ζ is a *complex* Gaussian field with E ζζ = 0 and E ζ(z)ζ̄(z′) = Π(z,z′)/ρ.

*Proof.* K_V has parts I_n(s_n), with s_n the projected chain kernels, so its mean square is Σn!‖s_n‖². Since G_ψ = Σ⟨s_n, ψ^{⊗n}⟩, and E|⟨s_n,ζ^{⊗n}⟩|² = n!‖s_n‖² with different n orthogonal, the two agree. (This is the Segal–Bargmann identity. Prove it for finitely many cells and take the limit.) ∎

**It has to be complex.** With real chance bunching of the same size the answer is different, except when all scales are included. Check, m = ρ = 1. "Webs" is the average of S·S′ over pairs of webs that share their cell counts and nothing else ([shared.py](shared.py), [closed.py](closed.py)):

| Time, cell side in u and v | Webs | Complex | Real | All scales, W |
| --- | --- | --- | --- | --- |
| 4, 0.35 | 0.0843(3) | 0.0845(5) | 0.0877(10) | 0.0929 |
| 8, 0.71 | 0.0728(5) | 0.0725(6) | 0.0731(10) | 0.1369 |
| 8, 1.41 | 0.0399(4) | 0.0408(4) | 0.0346(5) | 0.1369 |
| 12, 1.06 | 0.0574(11) | 0.0589(6) | 0.0466(7) | 0.2861 |
| 12, 2.12 | 0.0188(9) | 0.0199(2) | 0.0115(2) | 0.2861 |

So "close to W when the cells are much smaller than 1/m" is right, but it's well below W already at cells of about 1/m.

**Growth for large L. ESTIMATE, supported by runs; not proved.** Take a sharp cut-off, |q| ≤ Λ in time and space, in the pair's rest frame. A particle at rest can only be scattered into momenta up to Λ, and each of those adds noise. For Λ well below m,

> **rate ≈ m²Λ/4πρ, that is κ·Λ/πm**, against κ = m³/4ρ for all wavelengths.

| Λ/m, m⁴/ρ | Measured rate ([band.py](band.py)) | Predicted |
| --- | --- | --- |
| 0.1, 2 | 0.0153(13) | 0.0159 |
| 0.2, 2 | 0.0310(21) | 0.0318 |
| 0.4, 1 | 0.0304(19) | 0.0318 |
| 0.4, 2 | 0.0566(40) | 0.0637 |

**So long wavelengths soften the growth in proportion, but don't switch it off.** There's no threshold at 1/m. The noise stays small over a time τ if L is more than about m²τ/4πρ, taking Λ = 1/L.

**[MINE, PROVED] Homogeneous universes force almost nothing.** Let the rule know the time of each point in a₀ = 1, and let K_t = E₀[S | the times of the points]. That's S averaged over where the points sit on each time slice.

- **It's exactly right on average for every a(t), near flat or not.** Given the times, the places are uniform on each slice, whatever a(t) is.
- **It's the quietest rule that is**, and for mτ ≥ 2, **E₀K_t² ≤ ¼(e mτ/2)^{m²/ρ}**. That's a tiny power of time when m² is much less than ρ.

*Proof.* Averaging j points over slices of width ℓ = 2δ, with δ the time to the nearer end, turns the chain product into B_j/Πℓ_i, with B_j = ∫(dk/2π)Π sin(ωd_i)/ω over the j+1 gaps d_i. Give each point the gap on the side of its nearer end. One gap is left over. By Cauchy–Schwarz on that gap and one other, B_j² ≤ ¼m^{−2j}Π min(mδ_i,1). So the j-th part of the noise is at most ¼(m²/ρ)^jΛ^j/j!, with Λ = ∫₀^τ min(mδ,1)/2δ dt = 1 + ln(mτ/2). Add up. ∎

At m = ρ = 1 the webs give 0.073, 0.049 and 0.035 at times 4, 8 and 12, where W is 0.093, 0.137 and 0.286. The formula, run separately, gives 0.070(2), 0.049(2) and 0.040(2) ([times.py](times.py)). The last is 1.8 standard errors high. At time 16 and ρ = 2 they give 0.0165(4) and 0.0162(5). Runs at times 32 and 64 ran out of time.

**Does it matter physically?**

- **In 2D, only as a statement of principle.** With an electron's mass and Planck density, 1/κ is 3×10²⁴ s, millions of times the age of the universe.
- **In 4D, the forced part looks negligible. ESTIMATE [MINE], not simulated.** There the geometry enters as m²√(1+ψ). Ignoring the small bias from the square root, the same argument gives a rate of about m²Λ³/96π²ρ for Λ below m, and m⁴Λ/16π²ρ above it. For an electron, even with Λ near the Planck scale (where ignoring that bias is doubtful), that's one e-fold in about 10⁴⁸ s. The step-by-step rule takes minutes. **So the 4D "four minutes" isn't forced by having to follow smooth geometry.** Nobody has a rule using order alone that takes advantage of this.

## 4. Theorem 2

**The proof is right.** The bump shifts the wave by a fixed amount while the law of the web hardly changes.

**It needs less.** Exactness makes the first-order response an L² function of position. The true one includes a measure on a 2-sphere, which isn't. That's seen by smooth bumps of any gentleness, so nothing need be finer than the web.

**There's an even shorter reason. [MINE]** In 4D volume goes as a⁴ and mass squared as a². So even for one uniform patch, a rule would need the square root of the average density. *No function of a Poisson count has an average equal to the square root of its mean*, because averages are analytic in the mean and square roots aren't. For uniform rescaling, with a not told to the rule, this is [H1](../check-repairs/THEOREMS.md)'s argument (KNOWN in part). It works for rules told the positions, over any short range of densities, and needs only finite averages.

**[MINE, PROVED] Blurring doesn't rescue it.** *Take smooth source and detector, m > 0, 4D, conformal coupling. No function of the web with a finite mean square has the right average for all small smooth ψ away from the source and detector, provided that φφ′ isn't zero everywhere there.* (φ is the wave from the source, φ′ the backward wave from the detector.)

*Proof.* The second-order part of E_ψK is a square-integrable kernel applied to ψψ. So it tends to 0 along ψ_n = χcos(n k·z), with k not null. The true second-order part is (m²/8)∫φφ′ψ² plus (m⁴/4)∫φ′ψG(ψφ). The second tends to 0 because G gains a derivative. The first tends to (m²/16)∫φφ′χ², and χ can be chosen to make that non-zero. ∎

**What this rules out is exactness, not good rules.** An estimate of a square root can be very nearly unbiased when a patch holds many points. So Theorem 2 is no obstacle to physics.

## 5. Is it trivial?

**The uniqueness is.** "A Poisson family with free density is complete, so the unbiased estimate is unique and is the one with least variance" is the Lehmann–Scheffé argument, taught in statistics courses ([summary](https://en.wikipedia.org/wiki/Lehmann%E2%80%93Scheff%C3%A9_theorem)). A statistician would call it one line. I ran two quick searches and found no paper with the Poisson-web version, but **that isn't a full search**.

**What's left:**

1. In 2D a conformal change of metric *is* a free change of density, with the order fixed. So the theorem applies without choosing an artificial family.
2. In 2D the true wave depends on that density in just the way that lets an exact rule exist. That fails for almost every other field (section 6).
3. The unique rule is a known one, Johnston's, and its noise grows exponentially.
4. So quiet exact rules, such as Gravity 13's ½L_N, are exact only because they were told that space is flat.

**What a causal set theorist could use:**

- **"Exact on average in every 2D web" leaves one rule: Johnston's.** Don't search for a quieter one. Linearity in the source, or using order alone, isn't needed for this.
- **[MINE, PROVED] In any dimension, a rule's average fixes the rule.** Two rules with finite averages that agree on average on all webs near one conformally flat one are the same rule. So its noise can't be cut without changing its average on some curved web. The only choice is *which average*.
- They'd probably reply that exactness at finite density was never asked for. Averages are expected to be right only at scales much larger than the spacing. That's a fair reply, and section 3 is the answer to it.

## 6. Does it reach other cases?

**(a) Massless field in 4D (D142).** Changing only the conformal factor is enough for a no-go, since a rule for all metrics must cope with those too. *Conformal coupling:* **PROVED [MINE], and nearly empty.** For a strictly timelike pair the right answer is 0, so the only exact rule is K = 0. With blurred ends the answer doesn't depend on ψ, so the only exact rule is a fixed number that ignores the web. No rule that reads the web is exact at finite density. *Minimal coupling:* **PROVED [MINE, brief]** for a timelike pair: the first-order response is two derivatives of a measure on a 2-sphere, so no rule with a finite mean square exists. With blurred ends the same follows from the second-order term −⅛ψ²∂φ·∂φ′, using waves with k·∂φ = 0. That needs ∂φ·∂φ′ ≠ 0 somewhere. *D142 itself* asks about strength on the light cone as density goes to infinity. **It isn't settled by this.** There a rule sees intervals of every volume, not one, so the noise can be shared out. **CONJECTURE:** at first order in curvature, exact with finite leading noise isn't excluded. I only sketched that.

**(b) Spin-½ and other fields in 2D.** **PROVED [MINE]:** for a Dirac field of mass m > 0, exactness is impossible, not merely noisy. The field sees m·a, the square root of the density. Under uniform rescaling the mass part of the propagator is odd in a, so it isn't analytic in the density. With blurred ends the second-order argument of section 4 works too, along directions that aren't null. A scalar with extra curvature coupling fails as well: its second-order term grows with k² (**CONJECTURE**, since I didn't check for cancellations). A massive scalar without that coupling is the lucky case.

**(c) Blurred source and detector in 4D.** **PROVED [MINE]**, section 4: still impossible.

**(d) Wave operators.** *"Sorkin's B is the only exact one"*: **FALSE.** It's only approximately right, and nothing is exact at finite density. In flat space, the average weight a rule gives to points at z is an ordinary function of z, while an exact d'Alembertian needs derivatives of a delta function. *"B is the only rule with its own average"*: **PROVED [MINE]**, for each fixed field on the points, by completeness. So choosing a smearing scale fixes the noise. There's no quieter operator with the same average on all nearby webs.

## 7. Ways out

1. **Accept a small error in the average.** The main one. It's all that real physics needs.
2. **Be exact only for geometry smoothed at scale L.** Noise falls as about 1/L in 2D.
3. **Be right to a finite order in curvature.** No exponential noise.
4. **Be exact on a smaller family:** flat space, de Sitter space with H told, or every homogeneous universe with time told.
5. **Tell the rule the geometry,** not only the points. With G_a as input it can simply return the answer.
6. **Use a web that isn't Poisson,** or whose density isn't fixed by volume alone. If counts didn't fluctuate, chance bunching wouldn't look like curvature.
7. **Sum over many webs,** or give the web its own dynamics. There's no agreed rule for that.
8. **Let the web define the wave.** Then there's no outside "true" average to match.
9. **Ask about something else.** The theorem bounds a two-point function's scatter, not a chosen observable's.

**Not ways out:** infinite mean square, extra random numbers, knowing the coordinates, gentle bumps only, long wavelengths only (if "exact" is literal), or looking outside the interval.

**Not covered:** other grainy spacetimes. This is one Poisson web at a time.

## Corrections to make in THEOREM.md

1. Theorem 1: replace "finite E_{a₀}K²" by "finite averages", once someone has checked section 1.
2. "This one does need bumps finer than the web": delete it.
3. "For a blurred source and detector the bound is finite": wrong for exact rules.
4. "The bound is the same" for wide bumps: true for all smooth bumps together, but not for a fixed set of wide cells. Point to section 3.
5. Say early on that exact near flat space means right to every order in the bumps.
6. "Averaged over chance bunching read as real curvature": true for all scales together. At a fixed scale the average is over complex bunching.

## Fair one-paragraph statement

> On a Poisson web in two dimensions, a rule for a massive scalar wave that is exactly right on average on every nearly flat web must be Johnston's path sum, whose noise grows exponentially. This is the standard uniqueness of unbiased estimates, applied to the fact that in 2D a change of metric is a change of density. It holds however gentle and smooth the bumps are, because "exact" means right to every order in them. It doesn't rule out useful quiet rules. A rule that follows only geometry smoothed over a length L is forced to have noise that grows more slowly, by about 1/L, and one that follows only homogeneous universes can be nearly quiet. For the 2D Dirac field, and for the massive scalar in 4D, no exact rule with finite noise exists at all, for the simple reason that no function of a Poisson count averages to a square root. All of this is about exact averages on one Poisson web.

**It doesn't meet the project's bar.** The most useful part for a specialist is section 3: the least noise for a given smoothing length. It needs its own referee and a full search.

## What this leaves open

- **Is there an order-only rule in 4D whose average follows geometry smoothed at scale L, with noise near the floor in section 3?** The floor looks tiny, so nothing here forbids it.
- **Prove the growth rate for smoothing at scale L.** It's an estimate with four supporting runs.
- **How much noise is forced if the average may be wrong by a fixed fraction?** Still not worked out.

## Files

[shared.py](shared.py), [closed.py](closed.py), [band.py](band.py), [times.py](times.py), each with a `.txt` output. All are my own code.
