# Does noise always grow when a field is stepped forward on one sprinkling?

Written blind: no other folder in `named-problems/` was opened. No specialist and no second agent has checked the proofs.
No novelty search was made, so nothing here is claimed to be new.

## Answer

**It depends, and what it depends on is locality.**

- **Local rules: always (PROVED, not refereed).** If U is not zero and dies off exponentially with proper time on each sprinkling, E φ² grows
  exponentially, in every dimension D ≥ 2. No choice of weights stops it. Tuning only slows it.
- **Constant weights: always (PROVED).** In D = 2 the rate is exact.
- **Non-local rules: not always (PROVED by example).** Any field defined directly as kernel × source is also the solution of
  a step-by-step rule. That rule has bounded noise, but its weights do not die off on a single sprinkling.
- The average cannot tell these cases apart. Two rules can have exactly the same average, one with bounded noise and one with exploding noise.

"Local" has to mean local on each sprinkling. Being local on average is not enough.

"Grows" means the mean square over sprinklings, at late times on an unbounded sprinkling at fixed density. In the
simulations the median of |φ| grows too, so this is not only rare events. That part is NUMERICAL.

## Set-up

Density ρ. τ is proper time, V is interval volume. G(x,o) is the response at x to a unit source at an element o, so
G = Σ over chains from o to x of the product of the U's. As matrices 1+G = (1−U)⁻¹. Write ū and ḡ for the averages of U and G.
Intervals along a chain do not overlap, so their contents are independent, and ḡ = ū + ρ ū∗ḡ exactly.

D_S F means: add the points S to the sprinkling and take the alternating sum of F over subsets of S
(for one point, F with it minus F without it). The standard Poisson chaos (Fock space) expansion says

> E F² = Σₖ (ρᵏ/k!) ∫ (E D_{z₁…z_k} F)² dz₁…dz_k.   (1)

Every term is a square, so any subset of terms is a lower bound. Nothing can cancel between terms. This is the main tool.

## Result 1. Constant weights (PROVED)

Take U = a for every related pair. This is Johnston's sum over chains (0806.3083, eq. 3.3), with a = "ab" there. Adding a point z changes nothing
except the chains through z, so E D_{z₁…z_k} G is exactly ḡ(z₁−o)ḡ(z₂−z₁)…ḡ(x−z_k) when the z's form a chain, and zero otherwise. By (1),

> m = ḡ² + ρ ḡ²∗m,  where m(x−o) = E G(x,o)².

If ḡ grows exponentially there is nothing to prove, because m ≥ ḡ². Otherwise the Laplace transform of ρḡ² in a time direction is finite for every λ > 0
and goes to infinity as λ falls to 0, because hyperboloids have infinite volume. So it equals 1 at some λ > 0, and m grows like e^{λτ} up to a power of τ.
This holds for every a ≠ 0 and D ≥ 2.

For D = 2 and a < 0, ḡ = a J₀(mτ) with m² = 2|a|ρ, so the average is bounded. Using ∫x K₀(cx)J₀(x)²dx = 1/(c√(c²+4)) (checked by quadrature),

> **λ² = 2|a|ρ(√(4+a²) − 2)**, so for weak noise **λ ≈ m³/(4ρ)**.

| a | V | exact E G² | simulated |
|---|---|---|---|
| −1 | 20 | 6.812 | 6.88 ± 0.08 |
| −1 | 50 | 66.9 | 64.5 ± 1.2 |
| −0.5 | 50 | 0.1989 | 0.1987 ± 0.0025 |
| −0.5 | 100 | 0.452 | 0.443 ± 0.006 |

## Result 2. Local rules (PROVED, not refereed)

**Theorem.** Let D ≥ 2. Let U depend only on the order of the interval, be bounded, and not vanish on every interval that can occur. Suppose

> (L) |E D_S U([y,x])| ≤ C K^{|S|} e^{−κτ(y,x)} for every finite non-empty set S between y and x.

Then E G(x,o)² ≥ c e^{λτ(x,o)} for some c, λ > 0 and all large τ. The same holds for φ with any bounded source J ≠ 0 that starts at a finite time.

**When (L) holds.** It is enough that |U| ≤ C e^{−κℓ}, where ℓ is the longest chain between y and x. Adding points only raises ℓ, so
|E D_S U| ≤ 2^{|S|} C E e^{−κℓ}. Along the axis of the interval there are about τ disjoint unit diamonds, each non-empty with fixed
probability, so E e^{−κℓ} ≤ C′e^{−κ′τ}. Weights that are a polynomial times (1−ε)ⁿ in the number n of elements also satisfy (L), as do weights with finitely many layers.
That covers Sorkin's operator and its smeared form (gr-qc/0703099, eqs. 1, 7, 7a), the general family in 1403.1622 (eqs. 3.1, D.2, D.3) and
Johnston's sum over links. Constants satisfy (L) trivially.

**Idea.** Compare two routes past an added point z. The field can stop at z, or one U can jump over z. For the noise to vanish these must cancel.
If the step into z and the step out of z have a large relative boost, any interval that jumps over z is long, even when both steps are short. Locality
then switches the jump off, and the stop at z is left with nothing to cancel it. The Lorentz group has infinite volume, so there is an unlimited supply of such points.

**Proof.**

1. *One link.* G is not identically zero, since G = 0 gives U = 0. Take the smallest interval order with G ≠ 0, with s elements. Place s points
   S realising it in a small enough interval. Then Γ(N,S) = E D_S G(w+N,w) is close to that value, since smaller orders contribute nothing. So |Γ| ≥ γ > 0 (take γ ≤ 1)
   on a compact set of positive measure. We can keep S strictly inside, and V(N) between two positive numbers a and b. If ū ≠ 0 then s = 0 works, and Γ = ḡ.
2. *Configurations.* Take nodes o = w₀ ≺ w₁ ≺ … ≺ w_{n+1} = x with steps Nᵢ = wᵢ − wᵢ₋₁. In cell i = [wᵢ₋₁,wᵢ] place a set Sᵢ. Each (Nᵢ,Sᵢ) is a boosted copy
   of a configuration from step 1. Rapidities lie in [B,R], in directions near +e for odd i and near −e for even i. Let Z be all added points.
3. *Exact expansion.* Chain intervals are disjoint, so D_Z of a product of U's is the product of D_{Z∩I}U(I). A point of Z that is neither on the chain nor inside one
   of its intervals gives zero. So every node is either on the chain or *covered* by one interval. If all nodes are on the chain we get ΠΓᵢ. Otherwise the sum factorises at the
   on-chain nodes, and each maximal run of j covered nodes gives an amplitude B.
4. *Bounding B.* Split a run into blocks, each covered by one interval (y,y′). If the block is w_a…w_b then y lies in cell a and y′ in cell b+1, because the previous
   node is at or before y and the next node is at or after y′. Cells have volume at most b, so everything happens in bounded volume. Put on each cell the measure ρdy plus unit atoms at the added points.
   The propagator within a cell has operator norm at most a constant c₁, whatever the boosts. Let η_m be the Hilbert–Schmidt norm of the covering kernel of a block of m nodes.
   - m = 1: with y = w−p and y′ = w+q, τ(y,y′)² ≥ 2p·q. For almost all p, q in their rest frames this tends to infinity as B → ∞. By (L) and dominated convergence η₁ → 0.
   - m = 2: the same, using τ² ≥ 2p·N for the step N between the two nodes.
   - m ≥ 3: τ(y,y′) ≥ ⌊(m−1)/2⌋ℓ(B) ≥ (m/4)ℓ(B), where ℓ(B) → ∞ is the least proper time of two consecutive steps. The block contains at most m+s(m+1) added points,
     so (L) gives η_m ≤ C′K′^m e^{−κmℓ(B)/4}.

   So for any δ we can choose B, not depending on R, with |B| ≤ (2δ)ʲ × (product of the j+1 factors |Γ| it replaces).
5. *No cancellation.* Let aₙ be the full amplitude divided by ΠΓ. Then aₙ = aₙ₋₁ + Σ_{j≥1} bⱼ aₙ₋₁₋ⱼ with |bⱼ| ≤ (2δ)ʲ. With δ = 1/12, induction gives aₙ ≥ aₙ₋₁/2, so
   |E D_Z G| ≥ (γ/2)^{n+1}.
6. *Counting.* Put this in (1). Each step carries a mass Q(R) = c(γ,s,ρ) × (hyperbolic volume of the allowed directions). This grows like R in D = 2 and like e^{(D−2)R} in D > 2. Choose
   R so that Q > 1. Two steps together have a bounded density with compact support, total mass Q² and mean step N̄. The local limit theorem gives E G² ≥ c Q^{2k}k^{−D/2} at
   x − o = kN̄ + O(1). E G² depends only on τ, so this covers all large τ, with any λ < 2 ln Q/|N̄|.
7. *General source.* φ̄ is not identically zero, because φ̄ = 0 gives J = 0. Put w₁ at a bounded time where φ̄ ≠ 0. Its past, back to when the source starts, is compact, so the
   same estimates hold with φ̄ as the incoming field. ∎

**What this closes.** Sum rules do not help. The d'Alembertian weights make a constant field pass z unscattered, but that only suppresses soft scattering. Weights
whose average is zero at every separation do not help either (tested below).

**Slower decay (PROVED in outline only).** If E D_S U merely tends to 0 as τ → ∞, at any speed, then step 4 still works for each fixed n. In D ≥ 3 with a uniform source the noise then grows
faster than any power of time. Whether it is exponential is open. So power-law weights are not a way out in D ≥ 3.

## Result 3. Counterexample without locality (PROVED)

Let K be any bounded function of the interval, and define φ(x) = J(x) + Σ_{y≺x} K([y,x])J(y). Then φ also obeys the step-by-step rule with U = 1−(1+K)⁻¹, and this U depends only on the interval. So every kernel field *is* a recursion.
Its noise obeys E φ² ≤ (sup J)²(1 + sup|K|√(Λ²+Λ))², where Λ is ρ times the volume of the past back to the source. That is at most a power of time. If J has compact support the noise is bounded for ever.

- Simplest case: K = a constant. Then φ = J + aΣJ and Var φ = ρa²∫J² exactly. The rule is U = a − a²(2-chains) + a³(3-chains) − …, so |a| = 1 gives the Möbius function up to sign.
- Its U is not local. By Result 1 with −a in place of a, E U² itself grows exponentially with τ. The rule survives only through exact cancellations between far-apart elements.
- By Result 2, **no bounded-noise kernel field can be written with a rule satisfying (L)**.
- *Same average, different noise.* For Sorkin's 2D rule we built a direct kernel K(n) whose average equals ḡ exactly at every separation (`samemean2d.py`). For ε = 1 it starts 2, 0, 2, 0.667, 1, … and
  tends to 1. Up to n = 200, |K| ≤ 2 (NUMERICAL). With a point source at V = 200, the kernel has E K² ≤ 4, while the rule gives E G² ≈ 4×10²⁰.

## Weak noise

**Lower bound in D ≥ 3 (PROVED, not refereed).** Take the smeared d'Alembertians, with ε = (non-locality density)/ρ and Λ = (ερ)^{1/D}. Each average in the proof scales so that covered and main terms have the same power of ε.
For example ḡ = ε × a fixed function of ερV, and E D_S U ∝ ε^{|S|+1}. So the constants do not depend on ε, and Q ∼ ε e^{(D−2)R}. Hence

> λ ≥ c Λ ε^{1/(D−2)}, which is c Λ√ε in D = 4.

A matching upper bound is CONJECTURE.

**D = 2.** The same argument gives only λ ≥ Λe^{−c/ε}. Scaling on the light cone suggests λ ∝ ε^{3/2}√ρ (CONJECTURE). Simulated rates divided by ε^{3/2}, after removing a τ^{−1/2} prefactor, are about 3.0 (ε = 0.1), 2.8 (0.2) and 3.2 (0.3).
A leading-order ladder calculation gives 0.81, **which does not match**. Early-time variances (`earlyvar.out`) show that corrections at ε = 0.1 are still a factor of 2 to 4, so ε is not yet small enough to test the 0.81. Treat it as unconfirmed.

**Size, if c is of order 1 (CONJECTURE).** In 4D with Planck density and non-locality length ℓ, the growth time is about ℓ³/ℓ_P². For ℓ = 10⁻¹⁹ m that is a few hours. It exceeds the age of the Universe only if ℓ is above about 3×10⁻¹⁵ m.
We have no value for c, and this treats φ as a classical field on one fixed sprinkling.

## Numerical checks

My own code, `sim.cpp`: point source, density 1. The rows are independent runs.

| rule | average | E G² as τ rises |
|---|---|---|
| D=2 Sorkin, ε = 1 | tends to 1 | 1.2×10³ (τ=3.2), 1.9×10¹⁰ (10), 4×10²⁰ (20) |
| D=2 smeared, ε = 0.3 | tends to 0.3 | 0.29 (3.2), 3.7 (10), 263 (20), 9.9×10³ (28) |
| D=2 smeared, ε = 0.1 | tends to 0.1 | 0.016 (6.3), 0.031 (20), 0.15 (40), 2.1 (71) |
| D=2 links × (−1) | decays | 6.8 (3.2), 1.1×10⁴ (10), 8×10⁸ (20) |
| D=2 zero-average rule | exactly 0 | 0.17 (3.2), 2.5 (10), 149 (20) |
| D=3 zero-average rule | exactly 0 | 0.26 (4.2), 10 (10.5), 142 (14.5) |
| D=4 zero-average rule | exactly 0 | 0.05 (3.5), 2.5 (6.9), 22 (8.8) |

- The zero-average rule puts opposite weights on two-element intervals, + if the two are related and − if not, balanced by the odds of each.
- E G² at the largest τ has heavy tails, so those entries are rough and probably low.
- *The key step was tested directly* (`cover2d.py`). For two steps of unit volume, the "jump over z" term was computed by quadrature against light-cone boost factor L. For Sorkin's rule it is −1.60 at L = 1, −0.25 at L = 8 and −0.0024 at L = 128, against a "stop at z" term of 1.354.
  The totals agree with separate simulations: −0.248 against −0.249 ± 0.099 at L = 1, and 0.703 against 0.846 ± 0.094 at L = 4.

**Side finding (NUMERICAL).** Johnston's 4D sum over links has an unstable *average* at finite density. With weight c = −m²/(2π√6 √ρ), the mode at rest grows at about 0.6 m³/√ρ (`mode4d.py`). This vanishes in his ρ → ∞ limit, which is the case his paper treats.
The simulated averages also grow. So 4D link sums are not a clean test of noise, and I used the zero-average rule instead.

## Counterexamples tried against local rules

1. Zero average response at every separation. Fails: higher terms in (1) survive, and the simulations grow.
2. Sum rules that stop soft waves scattering. Fails: hard scattering survives at large relative boost.
3. Making the "jump" cancel the "stop" for all steps. This needs E D_z U not to decay, which is exactly the non-local case.
4. Very weak weights. This slows the growth but never stops it, because the boost volume is infinite.

In a finite region, or with a cut-off on boosts, item 4 fails as an argument, and weak noise could stay bounded. Infinite Lorentz volume is essential here.

## Weakest steps

- Step 4 of the proof (the uniform bound on covered blocks), and the claim that its constants do not depend on ε. Nobody else has checked either.
- Condition (L) is about averages with added points. I have not shown that E U² decaying exponentially is enough by itself.
- Growth of typical, rather than mean-square, noise is only NUMERICAL.
- The boundary between exponential and power-law decay of U is open.

## Files

`sim.cpp` simulation. `exact2d.py` exact 2D series. `cover2d.py` jump term. `samemean2d.py` kernels with the same average. `ladder2d.py` weak-noise ladder. `mode4d.py` 4D average. The `.out` files are their outputs.
