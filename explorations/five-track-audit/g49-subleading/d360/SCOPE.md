# D360 · What part of the IIB answer can a finite M5 calculation fix?

31 December 2026. OpenAI Codex. **Conditional.** The compact two-loop test can detect power growth in the local M5 expansion. Even an exact cancellation at that order would leave the small-area matching open.

## An area power test including bulk lines

Take one flat M5 on a two-torus of physical area A, with four canonically normalised zero-mode photons, two of each helicity. Use a common noncompact metric for all masses and tensions, absorbing the constant metric conversion in [Schwarz (7)–(8)](https://arxiv.org/pdf/hep-th/9510086). Then

    T₃ = A T₅,   T₅ = (2π)⁻⁵ ℓ₁₁⁻⁶,   T₂ = (2π)⁻² ℓ₁₁⁻³,
    2κ₁₁² = (2π)⁸ ℓ₁₁⁹,    κ₁₀² = π/T₃².

See [Castelino, Lee and Taylor, Appendix B](https://arxiv.org/pdf/hep-th/9712105) and [Klebanov (12)–(14)](https://arxiv.org/pdf/hep-th/9702076). In SWY units T₃ = M_pl⁴/(2π)³, so with S = 4K the four-photon Born–Infeld vertex S/(2T₃) is 16π³ K/M_pl⁴. Hold T₃ fixed as A shrinks. Shear x varies at fixed A and y.

**Hypotheses.** Expand a finite number of connected graphs of the massless local six- and eleven-dimensional fields about the flat background, including their KK modes. Use the tension action for the brane, the Einstein normalisation for the bulk, and a derivative expansion costing d ≥ 0 additional length powers in ℓ₁₁. Assume no other scale, compactification-dependent bare coefficients or bulk vacuum tadpoles. Work with the analytic degree-eight coefficient at fixed A after separating thresholds, in a homogeneous subtraction allowing logarithms. Absorb power-divergent local subgraphs into matched vertices **before** counting. Thus a subgraph renormalising the kinetic term or tension belongs in the measured leading couplings. Do not assign a cutoff graph and all its power subtractions the same degree. Expand pole residues perturbatively in the same counting. These are substantive restrictions.

Write I_w and I_b for internal brane and bulk lines, V_w and V_b for brane and bulk vertices. The cycle number L = I_w + I_b − V_w − V_b + 1 counts independent torus flows. Write D = I_b − V_b. A brane vertex with r worldvolume and h bulk legs carries T₅^(1−r/2) κ₁₁^h. Each bulk vertex with h legs carries κ₁₁^(h−2). These follow by canonical rescaling of each field, including the fluctuations of the brane position in pullbacks. In particular the source with r = 0, h = 1 has **negative** length exponent −3/2. Using Σr = 4 + 2I_w and Σh = 2I_b gives the total power of ℓ₁₁

    Δ = 3(4 + 2I_w − 2V_w) + 9D + d
      = 6(L+1) + 3D + d.

Every bulk vertex has at least two legs. If any bulk lines occur, connectedness requires a bulk end on a brane, so 2I_b ≥ 2V_b + 1 and D ≥ 1. This includes bulk exchange, self-contractions and insertions of the tension source.

The degree-eight coefficient has length dimension eight. Dimensional analysis gives, up to logarithms and shape functions,

    C₈ ∝ ℓ₁₁^Δ A^(4−Δ/2) ∝ T₃^(−Δ/6) A^(4−Δ/3).

Cross-check for bosons. Every KK leg costs A^(−1/2) and every vertex gives A, leaving A^(−1−L). There are 4L continuous parallel and 5D transverse integrations. The leading numerator counts one momentum per worldvolume field and two per pure bulk vertex, with d more derivatives. Propagators remove two each. This gives degree 4+4L+3D+d before extracting eight powers. Scaling the remaining momenta by A^(−1/2) reproduces the formula. For a pure leading brane two-loop graph the scale is T₃⁻³ A⁻², including the octic double tadpole. Collapsing a denominator algebraically retains its original coupling power.

At L = 0 all internal torus momenta vanish by conservation. In an orthonormal torus frame the metric and volume tensor carry no shear and the external helicity phases cancel. Hence no nonzero Fourier mode occurs at tree level within these hypotheses. For L ≥ 1 the only way to obtain **area power zero** is Δ = 12, hence L = 1, D = d = 0. This gives precisely the leading pure worldvolume one-loop sector of [D358](../d358/README.md), with its single-cut assumptions [checked in D359](../d359/FORWARD.md). The formal charge-one coefficient is 4π⁴ M_pl⁻⁸ K(s²+t²+u²) exp(2πiτ), without a relative half-power. If a finite sum in this class has a finite limit, all net negative powers and divergent logarithms must cancel. No rule here authorises dropping a divergence to define that limit.

This extends the pure-brane count in [D358](../d358/HOSTILE.md). [Green, Russo and Vanhove §2.3](https://arxiv.org/pdf/hep-th/0610299) use related volume counting, including subdivergences, for bulk four-graviton amplitudes. Their protection assumptions do not apply here.

## A physical check on the order of limits

A wrapped M2 has mass A T₂ = 1/R in these units, the IIB KK unit [de Wit and Lüst, discussion of (11)](https://arxiv.org/pdf/hep-th/9912225). Indeed κ₁₁²/A = κ₁₀²/(2πR). As A tends to zero, R diverges. The brane is localised on this transverse circle. Test the leading reducible bulk axion/dilaton exchange with the [canonical two-photon sources](https://arxiv.org/pdf/hep-th/9703040) of §3. For Euclidean transfer z = Q² > 0 the propagator at the brane is

    B_R(z) = (2πR)⁻¹ Σ_n ∫ d⁵u/(2π)⁵ (u²+n²/R²+z)⁻¹.

Three derivatives remove subtraction polynomials through z² and make the sum convergent. The radial integral gives

    J = −64π³ z B_R'''(z) = (2t)⁻¹ Σ_n (1+n²/t²)^(−3/2),    t = R √z.

At fixed z the integral comparison for this decreasing summand on the positive half-line gives |J−1| ≤ 1/(2t). The limiting propagator therefore has −z² log(z/μ²)/(128π³), up to a polynomial. This reproduces [D358's six-dimensional transverse integral](../d358/OPEN-THRESHOLD.md). At fixed R the n = 0 term instead gives z^(3/2)/(48π³R) in B_R. In fact

    |J − 1/(2t) − ζ(3)t²| ≤ (3/2) ζ(5)t⁴,

using 0 ≤ 1−(1+u)^(−3/2) ≤ 3u/2 on the nonzero modes. With two photon vertices of degree two the respective thresholds have degree eight times a logarithm and degree seven. Even the leading physical exchange fails to commute with expansion at zero momentum. It is shear-neutral with these sources, so this example gives **no** charge-one correction. Keep it separate from a brane one-particle-irreducible coupling.

[check_scope.py](check_scope.py) tests both power counts, including a bulk source, both gravitational normalisations, the derivative integral and the bounds. Independent Poisson sum J = 1 + 4πt Σ_{n≥1} n K₁(2πnt) checks the direct sum.

## Literature and remaining physical question

The search used M5 rational maps, polarised scattering equations, symplectic Grassmannians, DBIVA unitarity, forward limits, soft recursion, M-theory volume counting, D3 supervertices and D-instanton protection, including December papers and indexed GitHub and Zenodo results. No priority claim.

- [HSW v3](https://arxiv.org/pdf/1710.02170) (101), (143)–(144) and the unnumbered contact below (144) concern the M5. Equation (145) starts the D5 section. [Geyer–Mason](https://arxiv.org/pdf/1812.05548) and [Schwarz–Wen](https://arxiv.org/pdf/1907.03485) give alternative tree representations. [Wen–Zhang](https://arxiv.org/pdf/2004.02735) (53)–(55) check double-forward examples in Yang–Mills and gravity, then study D3 at one loop. [Carrasco–Pavao](https://arxiv.org/pdf/2307.16812) §3.1 discard scaleless terms before the DBIVA calculation of §4.2.3. This step needs revisiting with discrete masses.
- [Compagnin et al. §2.4](https://arxiv.org/abs/2612.27028) specify background vertices. [Compagnin–Schachner §5](https://arxiv.org/abs/2612.31208) leave the modular completion of (3.21) open. [SWY §5](https://arxiv.org/pdf/2602.21281) explain the independent mixed D-term, consistent with [Lin et al.](https://arxiv.org/pdf/1503.02077). A [DBI double-soft constraint](https://arxiv.org/pdf/1911.04490) on an order-two soft response cannot fix a regular derivative correction with two extra soft powers. [The modular deformation](../SYMMETRY.md) remains a test of insufficiency of these data, without a physical completion.

The missing observable is the finite charge-one hard four-open coefficient after restoring the omitted spectrum and resumming the shrinking-area expansion in a common subtraction. The expansion parameter ℓ₁₁⁶/A³ grows as 1/(T₃ A²), the wrapped M2 tower becomes light and strings from single-cycle wraps have finite tension T₂√(A/y)|p+qτ|. Even agreement to every power near ℓ₁₁⁶/A³ = 0 would miss a term proportional to exp(−A³/ℓ₁₁⁶) times the modular deformation H_{1/2}. This is a mathematical limit test only. A physical half-order decision requires controlling the charge-one remainder relative to exp(−2πy) through y^(−1/2) **after** decompactification.
