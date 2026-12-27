# K10: do exact energy statistics tame the crunch? No, not by this route

**27 December 2026. Problem Q0064. Q0066 was not attempted.** A fresh AI referee [worked it out before seeing this report](REFEREE.md). The main answer held. One proof had a hole, which the referee closed, and one table row was FALSE. This page has the corrections. No specialist has looked at it. This doesn't meet the bar of a real step forward. It's a dead end with a clear reason.

## The answer

The first step works. Every path that winds around the universe can be written with only two energies, so the exact two-level density can be put in. **But it can't remove the growth at the crunch.** The statistics only change how likely each size of universe is. The growth happens in a universe of any fixed size, so reweighting the sizes leaves it there. If anything, the exact statistics make it faster.

Two limits on this claim:
- It covers the paths in eq. 6.12 of 2501.02632: those that wind n times around one loop. Paths that thread through extra handles in other ways are left out (see "What stays open").
- It takes the source's setup as given: a heavy observer at rest, and a free matter field.

## Has someone done it already?

We found no earlier calculation (searched 27 December 2026).

- **Source, 2501.02632, section 6.1 and Discussion.** It writes the two-point function at leading order, says non-perturbative corrections are left "for future work", and asks whether "this accumulation of divergences can be resolved by non-perturbative corrections".
- **The other seven named papers** (2612.37835, 2505.20390, 2611.03789, 2511.09624, 2608.26253, 2412.14014, 2511.01400). We searched the TeX of each for the crunch, winding paths and the sine kernel, and read only the passages that came up. 2612.37835 has a matrix-model recipe for measurements in a crunching universe, but tests it on the dilaton, away from the crunch. 2611.03789 finds inner products at fixed topology. None has this two-point function.
- **Citations.** INSPIRE lists 102 papers citing the source. We read all the titles and searched the abstracts. We also searched the TeX of eight of them, including 2602.22153 and 2607.14213. None has it. The nearest is 2602.22153: it has matter correlators in a crunching universe at fixed topology, and says averaging over the size removes the light-cone spikes. It gives no growth law and uses no level statistics.
- **Nearby.** 2402.00098 writes the wormhole two-point function with its winding sum, then keeps only the path that doesn't wind. 2501.02359 has two-energy formulas for paths that don't cross. 2202.03130 studies matter near this crunch using images.
- Four arXiv searches, web searches, Zenodo and GitHub turned up nothing closer.

That a field on a shrinking circle grows like a logarithm is standard, so we count it as KNOWN.

## The formulas

Units: E = s²/2, φ_s(ℓ) = 4K_{2is}(4e^{-ℓ/2}), and ρ₀(s) = s sinh(2πs)/4π², which makes the φ_s orthonormal. Constants may differ from the source's by a normalisation.

The source's formula (its eq. 6.12) is

    F = Σ_n ∫ dℓ_i dℓ_f dℓ φ_β(ℓ_i) φ_β'(ℓ_f) e^{-Δ_O ℓ} I₄(ℓ_i,ℓ,ℓ_f,ℓ) G(z_n)
    z_n = 1/ξ_n = sin t₁ sin t₂ + cosh(nu) cos t₁ cos t₂,     sinh²(u/2) = e^{(ℓ_i+ℓ_f)/2 - ℓ}
    G(z) = Q_{Δ-1}(z ∓ i0)/2π

Here u is the size of the universe and n counts the windings.

### 1. Two energies are enough (PROVED for powers of one simple loop)

The n = 0 term must be kept separate, with one density, or it becomes infinite. This is our extension of eq. 6.12: the source writes only the leading order.

For n = 0, z doesn't depend on u, so the lengths integrate out. One energy is left, and the term is G(cos(t₁-t₂)) times the norm.

For n ≠ 0, G depends on the lengths only through u. Write μ(u; E₁,E₂) for the weight of size u with energies E₁ and E₂ on the two boundaries. Then

    F_n = e^{-2S₀} ∫ dE₁ dE₂ ⟨ρ(E₁)ρ(E₂)⟩ e^{-βE₁-β'E₂} ∫ du μ(u;E₁,E₂) G(z_n)

    μ = coth(u/2) ∫ dq/2π (sinh u/2)^{2(δ-iq)} ∫ ds ρ₀(s) γ_{Δ_O-δ+iq}(s,s) γ_{(δ-iq)/2}(s₁,s) γ_{(δ-iq)/2}(s,s₂)

    γ_D(a,b) = 2^{2-2D} Γ(D±ia±ib)/Γ(2D),     0 < δ < Δ_O

*Why.* Fix a simple loop w around the universe. The two geodesic loops of lengths ℓ_i and ℓ_f, together with the observer's line, bound a ring with no handles in it. The geodesic for wⁿ stays inside that ring for every n, because the ring is convex. All extra topology therefore sits outside, in the two boundary wavefunctions. That replaces ρ₀(E₁)ρ₀(E₂) by ⟨ρ(E₁)ρ(E₂)⟩ and nothing else. The formula for μ comes from writing φ_s(ℓ)²e^{-Δ_Oℓ} as an inverse Mellin transform.

**A trap.** I₄ also contains a ρ₀(s). It belongs to the ring, so it must *not* be swapped for the exact density. Swapping it would count three energies and be wrong.

### 2. The growth survives any allowed spectrum (PROVED for β = β′ and Δ_O > 1/2, given eq. 6.12)

Put t₁ = 0 and ε = cos t₂, and let L = log(2/ε), which goes to infinity at the crunch. Let μ(u) be the total weight after the energy integrals. Substituting x = nu gives an exact identity:

    F - F₀ = 2 ∫₀^∞ dx M(x) G(ε cosh x),     M(x) = Σ_{n≥1} μ(x/n)/n

- For x well below L, G is close to the constant g₀ = G(0). For x above L it dies off exponentially. In between it has only a logarithmic spike, which integrates to something finite.
- As x → ∞, M(x) → ∫ du μ(u)/u, because the sum becomes an ordinary integral.

So

    F → 2 g₀ L ∫ du μ(u)/u,     g₀ = ± i e^{±iπ(Δ-1)/2} Γ(Δ/2) / [4√π Γ((Δ+1)/2)]

The constant g₀ is never zero. At leading order μ(u) is positive, because it is a product of positive wavefunctions, and it falls like u^{2Δ_O-1} at small u. The integral is then finite and positive for Δ_O > 1/2. **The two-point function grows like log(1/ε).** With both points near the crunch, the same reasoning gives a growth of order L².

**Why it can't cancel (the referee's argument).** The middle energy in I₄ can be integrated out exactly. With x = 4e^{-ℓ_i/2} and y = 4e^{-ℓ_f/2} it gives a constant times K₀((x+y) cosh(u/2)). Then, up to a positive constant,

    μ(u) = coth(u/2) sinh(u/2)^{2Δ_O} ∫₀^∞ dη Q_β(c) Q_β'(c),     c = cosh(u/2) cosh η
    Q_β(c) = ∫₀^∞ dx x^{Δ_O-1} e^{-xc} Σ_i e^{-βE_i} K_{2is_i}(x)

For β = β′, which is what an expectation value needs, the weight is an integral of squares. So μ(u) ≥ 0 for any spectrum and ∫μ/u can't cancel. If ∫μ/u converges, the growth is 2g₀L∫μ/u. If μ has a plateau, the integral diverges and the growth is faster than L. For β ≠ β′ there's no proof, but every entry we tried on a grid of energies was positive (NUMERICAL).

*An earlier version called this proved for any density without ruling out a cancellation.*

### 3. What the exact statistics do (derived for large u; NUMERICAL check below)

At large u, for nearby energies,

    μ(u; s₁,s₂) → γ_{Δ_O}(s,s)/(π ρ₀(s)) · cos(u(s₁-s₂))  +  a term in u(s₁+s₂) that averages away

So the size u plays the part of time in the spectral form factor. The sine kernel plus the contact term then give

    μ_extra(u) = e^{-2S₀} ∫ ds e^{-(β+β')s²/2} γ_{Δ_O}(s,s)/(π ρ₀(s)) · min(u/2π, e^{S₀}ρ₀(s))

This is a ramp and then a plateau. It's positive, and it describes a small tail of very large universes. On the plateau ∫du/u itself grows like a logarithm. For levels with E ≥ 0:

| Distance from the crunch | Extra term, compared with the leading L |
| --- | --- |
| L well below e^{S₀/3} | about e^{-2S₀} L² |
| L between e^{S₀/3} and e^{S₀} | about e^{-3S₀/2} L^{1/2} |
| L well above e^{S₀} | about e^{-S₀} log(L e^{-S₀}), same sign |

*FALSE, now replaced: an earlier table gave e^{-2S₀} L everywhere below e^{S₀}. It missed how much the lowest energies count.*

**If every level has E ≥ 0, the exact answer grows like L log L.** The change only becomes large when log L is about e^{S₀}.

**With levels below zero it's far worse.** The averaged JT matrix integral has a small tail of them. One level at E = -κ²/2 makes the growth a power, ε^{-2κ}. The referee measured a rate of 0.39995 against a predicted 0.4. On average this takes over near L ~ S₀^{2/3} e^{S₀/3}, and with the full tail the average is infinite. So L log L needs a version of the theory with no levels below zero.

## Why the comparison with black holes fails

The idea of using level statistics is ours, not the source's. The source asks about a build-up of light-cone divergences, which it says are already smoothed in the two-point function. The growth in L is our reading of what's left.

The source suggests that very long winding paths signal large non-perturbative effects, as they do for old black holes. The comparison breaks down. For a black hole, the long length itself is paired with the energy difference E₁-E₂. Here the pair is the size u of one loop, not the path length nu. Near the crunch, a path of length nu ≈ L goes many times round a loop of ordinary size, so at leading order it doesn't probe tiny energy gaps.

The growth isn't a short-distance or high-energy effect either, which is what the domino's reviewer suspected. The short-distance spikes at each light-cone crossing are smoothed by averaging over u. For n ≠ 0 this holds for derivatives of any order at fixed t₂, because μ(u) is smooth. (The source says stronger divergences persist in derivatives. We only see that for n = 0, where nothing averages. We may be reading that sentence differently from how it was meant.) What's left is the uniform mode of the field on a circle shrinking to zero.

## Numerical checks

Script: `check_k10.py`. Run it as `python3 check_k10.py AB`, or `python3 check_k10.py C 60 1`.

| Check | Result |
| --- | --- |
| μ(u;s₁,s₂) from the length integral and from the Gamma formula, u = 0.5 to 16 | agree to within 0.1% |
| Total of μ against the norm | 1.0003 |
| Large-u law: coefficient of cos u(s₁-s₂), predicted 1 | 1.0003 |
| Growth per unit L, Δ = 0.7: predicted 0.07885+0.15475i | 0.07886+0.15477i |
| Growth per unit L, Δ = 1.5: predicted -0.07255+0.07255i | -0.07256+0.07256i |
| Random discrete spectra (e^{S₀} = 200): plateau of each against its own E₁=E₂ sum | totals 16.218 and 16.221 over 60 spectra; correlation 0.9999 |

**One weak spot.** The plateau averaged over spectra is noisy, because a few spectra with unusually low levels dominate. Five batches gave 0.27, 0.11, 0.30, 0.12 and 0.20, against a predicted 0.29. The spectrum-by-spectrum test avoids this and is the one to trust. We didn't test the ramp separately.

## What stays open

- **Other paths.** On surfaces with handles, some paths aren't repeats of one loop. They need more than two energies, and the source doesn't say how to continue them to real time. We expect they don't cancel the growth, but that's a CONJECTURE. So this isn't a proof that the full theory diverges.
- **A different rule.** Counting only the shortest path between the two points would drop the winding sum and the growth with it. That changes the definition, not the statistics.
- **Different physics.** Interactions, or a matter field that changes the shape of space, could matter. In this model the curvature is fixed, so the field can't push back on it.
- **Q0066.** The exact number of states in the expanding case needs a rule for the energy window. Nothing here supplies one.

**Suggestion.** Drop K10. Keep Q0064 open, with a note that two-level statistics can't settle it and that the open part is the paths through handles.
