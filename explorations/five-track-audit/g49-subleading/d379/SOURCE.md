# The source and what would fix the constants

We use the full amplitude convention of [COMPARISON](COMPARISON.md). Neither the log coefficient nor modularity enters the nonzero-mode argument. This note asks what more follows from the two-background comparison, which additionally requires the same leading action in rescaled frames.

## Fixing the constant without inversion symmetry

If ΔF=C, its zero Fourier mode is A y−C log y+B. Work at fixed Planck subtraction scale M, where M²=√y/α′ in the [SWY](https://arxiv.org/pdf/2602.21281v1) units (5.3). Use also ordinary single-scale annulus matching in flat noncompact space. At this order the annulus is of degree zero in y after the Planck conversion, apart from its momentum logarithms. The worldsheet depends on momenta through α′s, α′t and α′u. The constant dilaton supplies its Euler weight. With these hypotheses the finite part of an annulus after removing its logarithms in string units is a number. The tree gives A=2π⁵/3. No adjustable y-dependent local term is included in the Planck subtraction.

Here is a check that both infrared channels are necessary. Use M=1, H=⟨12⟩²[34]²=4K for --++ and λ=1/(2T₃)=4π³, κ₁₀²=π/T₃²=64π⁷. Take an s cut, with the two equal-helicity photons on each side. Use the canonical lower vertices and phase normalisations of [D358](../d358/OPEN-THRESHOLD.md) and [D376](../d376/THRESHOLDS.md).

* The two-open cut has product λ²⟨12⟩²[ℓ₁ℓ₂]²⟨ℓ₁ℓ₂⟩²[34]²=λ² H s². Only the two photons survive this state sum because one side already has eight Grassmann variables. The integrated massless two-body measure with identical state factor is 1/(16π).
* The one-bulk cut has product κ₁₀² H. The cross stress of two same-helicity waves is zero. The two real Maxwell/WZ couplings give the two halves of this product. The on-shell transverse integral is ∫d⁶r 2π δ(r²−s)/(2π)⁶=s²/(64π²), using the area π³ of the unit five-sphere. This channel is reducible through a single bulk line and is present in the connected four-photon observable.

These products hold away from forward kinematics. On each cut, the four-open Ward identities determine the other helicities from this component at generic momentum. Permute the labels to obtain the t and u cuts. At this degree there is no abelian cubic. The other one-loop open graph from a single six-open vertex is a local tadpole. External or zero-transfer closed attachments with a single propagator have no generic pair scale. With no external bulk waves there is no bulk tree of valence three or more along a single transverse path. This exhausts the scale-dependent logarithms.

Each cut is twice the absorptive part. Thus the coefficients of K Σ s²[−log(−α′s−i0)] are respectively

    4λ²/(32π²) = 2π⁴,          4κ₁₀²/(128π³) = 2π⁴.

Restoring M, log(−α′s)=log(−s/M²)+(log y)/2. Therefore F contains **−2π⁴ log y** in this convention and C=+2π⁴. The open channel alone would give half. Removing the entire single-bulk exchange as in a bulk-irreducible coupling, without fixing its finite matching, changes the question. [check_comparison.py](check_comparison.py) checks the factors and the ordered transport identities. This is a scale argument with the stated matching, not a numerical integration of an annulus.

## What follows without S-duality

Under the comparison hypotheses and moderate growth,

    F = (2π⁵/3)y − 2π⁴ log y + B
        + Σ_{k≠0} C_k exp(2πikx−2π|k|y).

Local data on just a weak-coupling strip suffice for this result there. With only (1) of COMPARISON the zero mode is left free. The [SWY leading one-instanton result](https://arxiv.org/pdf/2602.21281v1) (3.16) sets C₁=4π⁴. There is no relation here between C₁ and C₂. For example adding any real multiple of Re exp(4πiτ) preserves the equation, periodicity, growth and charge-one data. The test of [G49's cycle](../../g49-all-k/README.md) is independent of this argument.

## If full inversion symmetry is separately imposed

Assume additionally that F is smooth on the upper half-plane, invariant under SL(2,ℤ) at this scale and of moderate growth, with the equation holding globally and no interior sources. Integrating ΔF against hyperbolic area over a fundamental domain truncated at height Y gives Cπ/3=A in the limit. The paired edges cancel, and the top boundary contributes the x average of ∂_y F. This checks C independently of the cut calculation, conditional on invariance.

In these conventions the particular solution is

    F* = −2π⁴ log(y |η(τ)|⁴).

Use the product and modular transformation of the Dedekind eta function as in [Green and Gutperle](https://arxiv.org/pdf/hep-th/0002011) (1.1–2) and [SWY](https://arxiv.org/pdf/2602.21281v1) (5.1). The tree fixes the prefactor directly. Δ log y=−1 and log|η| is harmonic on the upper half-plane. The difference F−F* is harmonic, invariant and bounded at the cusp after removing the common linear and log terms. It extends over the cusp by removability and is constant on the compactified quotient. Equivalently its integrated squared gradient vanishes. Thus under these extra conditions C_k=4π⁴ σ₋₁(|k|), including C₂/C₁=3/2. This implication cannot be used to establish the integration cycle independently, since inversion symmetry is now an input.

None of these steps relates a D⁶F⁴ insertion to the four-open p⁸ normalisation. The leading displacement has a nontrivial p¹⁰ kernel, with a separate tilt test in [DISPLACEMENT](DISPLACEMENT.md). In particular the known [mixed p⁸ disk benchmark](../d378/TREE-BENCHMARK.md) enters a *lower factor* at p¹⁰. The absolute all-charge coefficients and the ordinary two-loop result at that order remain open.
