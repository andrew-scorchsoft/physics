# Which two-instanton action gives 3/2?

**Conditional result · G49 · 30 December 2026.** A reader using the matrix integral of [Scheinpflug, Wang and Yin (SWY v1)](https://arxiv.org/pdf/2602.21281v1) needs to choose how to continue the spinors. One explicit choice gives a determinant-one match to the exactly evaluated polynomial. The choice matters even when the Clifford algebra, reality tests and all bosonic coefficients agree.

## Statement

Take two D-instantons on one D3-brane at leading order. Use these inputs together.

1. Use the real Euclidean bosonic cycle, moment square and field scales of (4.11–14), with the single colour trace and the auxiliary field eliminated. Use Hermitian adjoints with orthonormal generators, conjugate stretched bosons, and no independent central double trace. Remove the trace of the four longitudinal coordinates and their eight partners. Retain the full transverse and dotted adjoints.
2. Use the **covariant adjoint vertex (4.9)**. Read (A.1) as an oriented Lorentzian volume element before the stated Wick rotation, with mostly-plus metric, (A.2) spatial axes and (A.4–13) charge and transverse tensors. This corrects the explicitly Euclidean wording of (A.1).
3. Use the **published mixed disks** (2.20), (2.25–26) in the same spin-field basis, extending the Chan–Paton trace as in (4.7), (4.12) and (C.3). Include the common dotted-index sign explained [below](#mixed-disks). Use the replicated Berezin orientation of footnote 5, (3.3), (3.10) and (4.2–8).

Then, writing C for the positive disk constant and h for the total real FI triplet, **the centred integral divided by the coefficient of p(2) in (4.23) is 3/2**, independently of C and h. In particular this holds at zero FI. With the conventions of (4.22), including the factor 16 for two complex colour doublets,

    Z₂(C,h) = 16 × 3 × 2¹⁸ π²³ C⁶ = (2²³ π²³ C⁶) × 3/2.

If in addition the leading external photon disks, group and string measures, and factorisation of (4.14–23) apply with the centre-of-mass power derived [below](#external-insertions), then the **ratio of leading coefficients c₂/c₁ is 3/2** after stripping the instanton exponential. The absolute one-instanton amplitude is an input to this inference.

The literal component reading of (4.11) fails the comparison. Its integral has not been evaluated here. We cannot infer the authors' intended convention, a different numerical answer for their implementation, an all-charge formula, or a test of S-duality from this discrepancy.

## How to reproduce

From the repository root run

    python explorations/five-track-audit/g49-physical-phase/check.py

The runner uses temporary working directories and the adjacent [finite-FI audit](../g49-finite-fi/README.md) from [PR #151](https://github.com/andrew-scorchsoft/physics/pull/151), commit d397ca5aa7bf4cafde7148cb3453da2c83d84fef, merged at 96b3f1424506e196d2cb9e836f3ea2fd604b8e73. It runs nine phase checks then all 19 earlier checks, including the saved-sample diagnostics. Use Python 3.12 with NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. No downloads, external notebooks or environment-specific input paths are needed. [Recorded phase output](phase-output.txt) ends where the earlier suite starts. See [earlier output](../g49-finite-fi/check-output.txt). Timings and floating diagnostics can vary. Exact comparisons, ranks and signs should agree.

## Oriented Wick rotation

Let g₀ and gᵢ denote the Euclidean matrices printed in (A.2). The upper a⁰ rotates to −ia⁴ below (4.14), whereas (4.9) contracts Γᴹ with **lower** X_M. Thus X₀ becomes +iX₄. Taking γ_L⁰=ig₀ gives effective γ_E⁴=iγ_L⁰=−g₀. The opposite sign fails the 4i components of both generator relations (3.11) with (A.6) at fixed spatial labels. The oriented pre-rotation product becomes

    −i γ_L⁰ γ_L¹ γ_L² γ_L³ = γ_E¹ γ_E² γ_E³ γ_E⁴ = diag(I₂,−I₂).

For example the upper 12 and 34 generators multiply as (iτ₃)(−iτ₃), the lower as (iτ₃)². Taking (A.1) literally with four Euclidean gammas gives square −1, inconsistent with the transverse Clifford relation in (A.12).

[wick-axis-check.py](wick-axis-check.py) checks all 16 generator pairs. [wick.py](wick.py) and [wick_disk_check.py](wick_disk_check.py) construct the spin tensors separately. With B=−C₁₀Γ_L⁰, complex conjugation followed by B defines a Lorentzian real structure. In the chiral embedding P of wick.py, PᵀBP is the negative off-diagonal exchange of the two eight-component blocks. Taking (θ,λ)=(x+iy,−x+iy)/√2 gives determinant i⁸=1 per complete pair. After rotation use independent Grassmann generators. No Euclidean reality projection is imposed.

**Negative control.** [challenge.py](challenge.py) flips all six transverse gammas while holding the mixed tensors fixed. Both Clifford algebras, Lorentzian Majorana compatibility, the longitudinal generators and the ten-dimensional volume survive. The continued (A.1) relation to the fixed six-dimensional basis fails. Thus the axis test alone leaves a relative sign. The [supersymmetry test](selection.md) rejects that sign under a separate premise.

## Mixed disks

The pair of stretched fields in (2.14) cancels the disk normalisation. Equations (2.11), (2.20), (2.25) and (4.12) identify χ=x/(2π√α′) and λ=θ_collective,dotted/(2πi). We read the upper internal index in (2.25) as normalisation shorthand for the dotted field with the lower internal index in (2.20), (2.26) and (4.12). The mass coefficient in the action becomes −2i and both trilinears carry +i in the placements in (2.26). No continued time coordinate enters these vertices.

With E=iτ₂, raising by E and lowering by −E gives xᵈλ_d=−x_dλᵈ. This applies to both w and its partner. Moving to the order of (4.11) reverses **both** coefficients. Changing (μ,μ̄) to (−μ,−μ̄) repairs both while preserving the mass and the top form. [mixed_dotted_check.py](mixed_dotted_check.py) checks the contractions and the (C.2–3) rescaling to −iC/2 and +iC.

We rely on published disk evaluations. The spin-block checks do not derive both ordered correlators. An independent derivation would need the restricted twist order of (A.36), both pictures in (A.40–43), ghost statistics and cocycles in the same adjoint basis. [Billò et al.](https://arxiv.org/pdf/hep-th/0211250), (2.32–35), (3.12–26) and Appendix A, support the representation assignments but use different axes and field definitions.

## Exact map and integral

At C=1 take σ=(iτᵢ,−I₂), Σ=(η,iη̄). The three adjoint action tensors from −C₁₀Γ on the specified embedding, after (4.12), are

    θθ     −i E⊗Σ       λλ     +i E⊗Σ*       θλ     +i σ⊗I₄ .

Here * is componentwise conjugation. The dual embedding gives the same tensors. In the [prior source conventions](../g49-finite-fi/source/REVIEW.md) map source bosons to sampler variables by

    A=(a₁,a₂,a₃,−a₄),  H=(−χ₂,χ₃,−χ₁,χ₄,χ₆,−χ₅),  V=E w*,
    h_sampler=diag(−1,1,−1) h_source.

This is real orthogonal. For sampler odd variables (θ,λ,U,V_f), the old variables are exp(−iπ/4)(−θ,λ,εU,εV_f), with ε=+1 for the (4.11) mixed order and −1 for converted (2.26). Their multiplicities 24,32,8,8 give determinant +1 and inverse Berezin Jacobian +1. [bridge.py](bridge.py) feeds the Wick tensors into the earlier colour expansion and compares all 44 × 72 × 72 Gaussian-integer coefficients after multiplying the pencil by √2. Each placement matches 228,096 entries including 1,856 nonzeros. The separate comparison to the floating sampler is a tolerance check. Only λλ acquires C, so the congruence persists at positive C.

The remaining steps use #151. The [polynomial Ward identity](../g49-finite-fi/ward/WARD.md) uses Pfaffian minors even on singular matrices. Integrability on bounded source sets removes the cutoff flux and gives the entire continuation. Scaling the raw integral gives C⁶ I₁(h/√C). At fixed nonzero real h the [uniform tail bound](../g49-finite-fi/tail/REPORT.md) controls the normalised small-C limit, with order L⁻² outside radius L and L⁻⁸ in the iterated upper limit. For |h|=2ζ the [local calculation](../g49-finite-fi/core/REPORT.md) gives 12ζ⁴/(π²ρ¹²) against π²ρ³ dρ from √ζ to infinity. Its integral is 3/2. The total Euler characteristic is 2, with boundary contribution 1/2. No joint regulator limit is needed. The Ward identity transports the result to h=0.

## External insertions

With T the trace moment and real exponential source +t·T the generating function relative to zero source is exp(8C t·t). A Fourier source inserts i and changes the quadratic sign. Each fourth derivative still gives 256C² per Kronecker pairing at k=2, invariant under the triplet rotation. The four centre-of-mass bilinears in (3.10), (4.17) saturate eight odd directions and acquire phase (−exp(−iπ/4))⁸=1 if transformed. The ghost and Wick factors i^(k²)(−i)^(k²−1) give i once.

With identity generator I/√k the four real translations give k², eight odd partners give k⁻⁴ and the group volume gives k⁻¹ᐟ². The resulting k⁻⁵ᐟ² replaces the k⁻⁷ᐟ² of (4.14), independently of the phase question. The insertion contributes k² relative to k=1 and (4.23) supplies √k after cancelling the group volume. Their product with k⁻⁵ᐟ² is one. Correcting this power alone while retaining p(2) would give 2. See the [G49 derivation](../../../papers/gravity/gravity-49/manuscript.tex) and [normalisation checks](normalisation.py). These checks do not independently fix the absolute external disk amplitude or justify a Lorentzian contour deformation.

## Provenance and open test

Andrew Ward asked whether the physical phase could be fixed independently of the target number. OpenAI AI researchers examined the Wick continuation, disks, ADHM reduction, exact symmetry constraints and external insertions. Three further AI reviews challenged the Wick, mixed and supersymmetry arguments, including the negative controls. Codex adapted the checks and assembled this account. The integrated runner and presentation have not had a separate specialist review. No priority or endorsement is claimed.

The smallest remaining physical test is to fix the transverse sign relative to both mixed orientations in a common normalised worldsheet basis, or establish the inherited variational symmetry on precisely this action with its measure. A literal correction to (4.11) cannot be inferred from matching an integrated number.
