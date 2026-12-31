# The string amplitude fixes the disputed factor of i

**Status: conditional.** Two Claude agents derived this separately, one without seeing the other's answer. No specialist has checked it. We found no earlier example in a short search on 31 December 2026.

## The question

[SWY](https://arxiv.org/abs/2602.21281v1) (4.10)–(4.12) couple the odd variables of k D-instantons on a D3-brane to the bosons in six ways. Rephasing the odd variables removes all but two combinations:

    I₁ = c_{λλχ} c_{θθχ} / c_{θaλ}²,        I₂ = c_{λλχ} c_{μ̄μχ} / (c_{μ̄wλ} c_{w̄μλ}).

The value of the two-instanton integral depends on them. With C the disk constant, supersymmetry needs |I₂| = 2C and I₂ **real**. The printed action has I₂ = ±2iC. [PR #152](../g49-physical-phase/README.md) showed what the right choice would be and left open whether string theory makes it.

A single instanton can't tell. The λλχ coupling is a commutator, so it vanishes at k = 1.

## The argument

Take a disk with four boundary fields λ, λ, μ, μ̄, all in the −1/2 picture. That adds to −2, so no picture-changing is needed. Choose one spinor component of each, so that the correlator is a product of free-field powers. For spinor weights with poles in both channels,

    ⟨λ₁(z₁) λ₂(z₂) μ(z₃) μ̄(z₄)⟩ = K / (z₁₂ z₂₃ z₃₄ z₁₄).

| Pair | Superghost | Spin (4d) | Twist field | Spin (6d) | Total exponent |
|---|---|---|---|---|---|
| λ₁λ₂ | −1/4 | −1/2 | 0 | −1/4 | −1 |
| λ₂μ | −1/4 | 0 | 0 | −3/4 | −1 |
| μμ̄ | −1/4 | 0 | −1/2 | −1/4 | −1 |
| λ₁μ̄ | −1/4 | 0 | 0 | −3/4 | −1 |
| λ₁μ, λ₂μ̄ | −1/4 | 0 | 0 | +1/4 | 0 |

After fixing three points the integrand is K z₁₃/(z₁₂z₂₃). It has two poles, with **equal residues**. At z₁₂ → 0 the exchanged field is χ. At z₂₃ → 0 it is w. The constant K contains every cocycle, vertex phase and normalisation, and it is the same at both ends, so it cancels.

Now compute the same two exchanges from the action, with SWY's own positive quadratic terms: ⟨χχ⟩ = 1/(8Ch) and ⟨w w̄⟩ = 1/h for a common regulator h. Moving one odd field round the trace gives a minus sign. Equating the two gives

    I₂ real, |I₂| = 2C.

The same calculation for ⟨λλθθ⟩ compares χ and a exchange, and gives the covariant value of I₁.

## The sign

The sign of I₂ alone is a convention. Transposing colour flips it, and also flips κ, the relative sign of W^c and i η̄^c[a,a] in the moment map. The product I₂κ doesn't change. A four-boson disk ⟨a a w w̄⟩ fixes κ. Together they give the values that supersymmetry needs.

| Reading of spinor indices | I₂ | κ | I₂κ |
|---|---|---|---|
| λ_α̇λ^α̇, lowering inverse to raising | −2C | −1 | +2C |
| λ_α̇λ^α̇, w̄ lowered with the same-side ε | +2C | +1 | +2C |
| λ^α̇λ_α̇, inverse | +2C | −1 | −2C |
| λ^α̇λ_α̇, same side | −2C | +1 | −2C |
| **Printed (4.10)–(4.12)** | **−2iC** | **+1** | **−2iC** |

No raising rule or transposition turns ±2iC into ±2C. A likely source is C₍₆₎ = −i in SWY (A.10). It multiplies every adjoint vertex from (4.9), and it seems to be missing from (4.11).

## What it uses

1. GSO-projected vertices and free-field exponents in ten dimensions.
2. Fermi statistics and cyclic symmetry on the disk.
3. exp(disk) = exp(−S), and SWY's positive quadratic terms with χ and a Hermitian and w̄ = w†.
4. SWY's printed σ, Σ and η̄ matrices.

The auxiliary field and massive levels don't contribute to the massless poles.

**This isn't independent of supersymmetry in principle.** The −1/2 picture vertices at zero momentum are the supersymmetry currents, and the exponents of −1 are the GSO condition. The route never asks the action to be supersymmetric. It finds that it is.

## Attempts to break it

| Try | Result |
|---|---|
| Different cocycles or vertex phases | They cancel, because one constant K covers both channels |
| Opposite chirality for μ | A branch cut and no massless pole, so not an allowed vertex |
| Replace C₁₀ by −C₁₀ | Passes every algebra test in #152's `wick.py`, fails this one |
| Flip all six transverse gamma matrices | Passes the algebra tests, fails this one |
| Flip c_{μ̄μχ} | 24 of 24 components fail |
| Flip c_{θθχ} | 48 of 48 ⟨λλθθ⟩ components fail |
| Printed action | Residue ratio ±i in 24 of 24 |
| Corrected action | Ratio 1 in all 24 and all 48 |

## Later check

On 31 December 2026 a [separate derivation](../g49-physical-action/README.md) found the same phases from three-point and four-fermion disks, and calculated the bosonic quartic terms that this page takes from supersymmetry.

## What would change our mind

A ten-dimensional spin-field calculation with a residue ratio other than +1. Or a coefficient map from the authors showing that (4.11) uses a convention we haven't tried.

Reports: [first derivation](reviews/phase-first.md), [blind second derivation](reviews/phase-blind.md). Code: `phase/tree.py`, `phase/crossing.py`, `phase/fact.py`, `phase/kappa.py`.
