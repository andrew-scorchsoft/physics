# Independent audit of Gravity 36, and what the bubble's wall does

**Started 30 December 2026. Written before any audit agent reported.**

Andrew Ward asked for this audit. The questions are Andrew's: is the claimed instability right and new enough to share with the authors of [2610.08939](https://arxiv.org/abs/2610.08939), and does it survive the real dark bubble, wall included? Andrew asked for blind derivations first and said an error or a "no" is worth as much as a "yes".

**What it feeds:** whether to write to those authors, and whether their cosmology has a parent space that lasts long enough.

**Own repo first:** `tools/related.py` finds R366, G36 and nothing else on this. G36 lists the wall as its main gap. No live branch touches it.

## Frozen tests

| Test | The claim dies if |
| --- | --- |
| A. Physical mode | A blind derivation that doesn't fix G36's gauge finds no gauge-invariant mode in the 8 below −4, or a different spectrum |
| B. Whole curve | A separate certificate finds any admissible background with no mode in the 8 below −4. Failing only −4.45 is a smaller failure |
| C. New | An earlier paper has the unequal-flux result |
| D. Wall | The wall can remove every growing mode while its own kinetic energy stays positive |

G36's scripts `referee-2-operator.py`, `referee-2-matrix.py` and `referee-2-rho.py` were replayed today and give their recorded output. That checks the certificate. It isn't an independent derivation.

## The lead's prediction for track D

Frozen here so that agents who aren't told it can confirm it or contradict it. CONJECTURE until then.

Away from a thin spherical wall, both sides are exact vacua from the family. The bubble keeps the symmetry of de Sitter space, so slice AdS5 as L²(dρ² + sinh²ρ dS4) with the wall at ρ₀. A scalar mode of mass m² then obeys

−(sinh⁴ρ χ′)′ + m²L² sinh⁴ρ χ = μ² sinh²ρ χ,

where μ² is its mass in the de Sitter space, in Hubble units. It grows if μ² < 0.

1. **Inside.** A trial mode that vanishes at the wall doesn't know what the wall is made of. With ν² = −4 − m²L², the regular solution at μ² = 0 first vanishes where tan(νρ) = ν tanh ρ, on the branch νρ between π and 3π/2. If the wall is further out than that, there's a growing mode for any wall with positive kinetic energy. The wall sits at sinh ρ₀ = 1/(H L₋), so the condition is a bound on H L₋: about 0.11 for the 8 at p1, and 0.0077 for m²L² = −4.45. The observed dark energy gives about 10⁻³¹.
2. **Outside.** The region runs to the boundary of AdS, so there's unlimited room unless a cut-off brane is added.
3. **Speed.** For a small H L₋, a wall that forces the mode to zero still leaves growth at about x₁/L per unit of proper time on the wall, where x₁ is the largest zero of K_iν. That's a few L at p1, against a Hubble time of about 10³¹ L.
4. **Before the bubble.** The parent grows its instability in a time of order L, times a logarithm of the starting size. The bubble waits about L e^B. Our quick estimate in the probe limit is B ≈ 24π²/(ℓ₄⁴ρ_Λ), about 10¹²³.

**What would kill it:** the solution isn't close to the vacuum away from the wall; the mode has the wrong sign of energy; the cut-off brane in the real model leaves too little room and the inside region is somehow excluded; or the wall's own fields have negative kinetic energy.

Numbers: [lead-wall-prediction.txt](checks/lead-wall-prediction.txt).
