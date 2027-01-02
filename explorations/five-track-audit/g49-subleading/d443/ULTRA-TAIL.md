# Ultra scalar tails: obstruction, then a rank-two finite-band repair

D443. Sources and assumptions as in the [main note](README.md). No specialist validation.

## 1. Exact obstruction to multiplying D440 and D442 pointwise weights

Take rank two, H=0, one real traceless scalar X₁(t)=r σ₃+s σ₁ cos(2πt), all others and w zero. Every spatial quartic commutator vanishes exactly and the kinetic action is bounded independently of r,s. The longitudinal offblock nonzero mode is size s, not 1/r when r≫1/s. Constant relative trace T=σ₃/√2 and offblock harmonic fermion M=σ₂ cos(2πt)/√2 have coefficient ∫Tr T[X₁,M]dt=i s (up to the common nonzero spin entry). For r=s^-2 the naive scalar low-trace weight r^-3/2 times high offblock weight r^1/2 gives r^-1=s², so it fails by 1/s. A small diagonal holonomy can be added if a nonvanishing Haar stratum is desired. This is an exact failure of an entry estimate, not proof of signed or absolute integral divergence.

At a commuting background a longitudinal root scalar has only temporal frequency mass; the other eight scalar modes have combined scalar-gap and frequency mass. Treating all nine as scalar-gap massive is a different model. The following repair keeps the longitudinal degree of freedom, using actual positive action energy boxes and a finite-dimensional odd frame rather than an asserted cancellation of an arbitrary determinant.

## 2. Bosonic widths after a common linear shift

At a relative rank-two ultra node r≫T(E)/s, choose the spatial direction L₀ with a scalar eigenvalue gap ≥c r and diagonalize it by the constant gauge. H is bounded O(1/s), so this can be chosen from the nine spatial scalar matrices alone. Let L=L₀+Y_L. The B1 zero-mode interblock widths after including the bounded moment-map shift are P(E)/r. Set the anti-Hermitian finite-band offblock matrix Ω(t) by [L₀,Ω]=Y_L,off (zero constant mode). Its coefficients and sup norm are ≤sP(E)/r and derivative ∂ₜΩ/s≤P(E)/r. Retain Y_L,off at width s. For all other spatial scalars let

    Y'_j = Y_j + [Ω,X₀,j].

Then Y'_L=Y_L−[L₀,Ω]=Y_L,diag. This is a triangular linear change of the nonzero scalar coordinates at fixed zero modes, determinant one. Each shifted field is still in the finite band and O(sP(E)) in sup norm: the shifted offblock commutator with X₀ has a center difference bounded by O(r), since common centers commute.

Project [L(t),X_j(t)] onto its nonzero Fourier component. The exact identity (interpreted component by component, before any loss of nonlinear frequencies) is

    [L₀,Y'_j] =
      [L,X_j]_nonzero + [Ω,[L₀,X₀,j]]
      − [Y'_L,X₀,j] − [Y_L,Y_j]_nonzero.

The first term is bounded on energy boxes by B1's full commutator control. The second is small since the zero-mode commutator is bounded by P(E), and the last is bounded by s²P(E). The offblock part of the third is bounded by sP(E)/r, as Y'_L is diagonal and X₀,j offblock is P(E)/r. The Sylvester inverse of [L₀,·] on this root gives width P(E)/r for every transverse Y'_j,off. For the unselected root harmonic there are therefore eight transverse real scalar widths r^-1 and one longitudinal width s per real color/time generator. The corresponding 16 odd rows may have weight √r. The total volume/Pfaffian power per high real generator is (r^-8 s) r^8=s, exactly the moderate-regime kinetic factor.

The same Sylvester construction and linear width estimate can be made across many well-separated ultra clusters by choosing a common scalar direction with all intercluster projected gaps comparable to their original gaps (a finite-rank directional cover), and form Ω from all large offblock pairs. The estimate above extends to transverse widths across these cuts when the hierarchy is kept. This alone does not establish all the odd row bounds for general k.

## 3. Rank-two odd coordinate change

Use the orthogonal color basis initially defined by B1, then the spectral gauge L₀ at the ultra relative split. Use P for the finite Fourier projection, and perform the first-order compressed frame transformations

    T_a' = P(T_a−[Ω,T_a]),      M' = P(M−[Ω,M]),
    m' = P(m−Ωm)

on adjoint and fundamental odd coefficients, with the corresponding dual transformation on conjugates. Here M,m may include a Fourier harmonic, T_a is any constant low trace, and the frame is used as a linear basis for the odd variables, not a physical gauge transformation of field configurations. Its norm differs from the identity by O_N(sP(E)/r); taking the ultra threshold r>T(E)/s with suitable T gives uniform invertibility and upper/lower determinant bounds at fixed N. Dependence on bosons is allowed in a pointwise Berezin integral; the Jacobian is bounded, not assumed equal to one. The excluded identity θ_CM shift is invariant under the frame. For low trace rows the projection is unnecessary because Ω is in the band. One may use only the low trace adjoint transformation, triangular with unit determinant, as an alternative, but the following argument uses the stated full frame.

**Adjoint trace to offblock.** For a constant diagonal T, define δT=−[Ω,T]. The leading longitudinal coupling cancels in [T+δT,X₀+Y]: replacing Y=Y'−[Ω,X₀], the linear terms combine into [T,Y']−[Ω,[T,X₀]], rather than a bare longitudinal [T,Y]. Since [T,X₀] and the offblock shifted Y' are P(E)/r, those terms are bounded by P(E)/r. The residual quadratic term [δT,Y] is bounded by s²P(E)/r. Likewise the kinetic coupling derivative of δT is bounded by P(E)/r, and [H,δT] by P(E)/r because ||H||=O(1/s). The adjoint row norm bound O(P(E)/r) survives the bounded frame transformation of the other root row. With low trace scale r_a≤r and offblock row weight √r this is sufficient: 1/r≤r_a^-3/2√r. The estimate permits the low trace's own scale to be smaller than the relative split.

**Adjoint trace to diagonal zero/high.** This is the step special to rank two. Two diagonal color matrices lie in span(I,σ₃), and their unprojected first-order rotated images still commute pointwise, even with a Fourier multiplier e^(2πint) on the second. Hence the zero or high diagonal row has zero unprojected Yukawa pairing with a low trace. A projection loss E_M of the second row is supported solely outside the finite band and is O_N(sP(E)/r). Its contraction with a static X₀ and T, or with a single in-band δT and X₀, or with Y and constant T, vanishes by Fourier orthogonality. The only remaining scalar product with Y and δT is bounded by P(E)s³/r². For two low traces there is no projection loss. In the kinetic pairing of a constant rotated trace and a rotated diagonal harmonic, the matrices are linear combinations of I and the same rotated σ₃. Their H commutator pairing vanishes by cyclicity; derivative pairing at n=0 is a total derivative. At n≠0, the constant and trace-linear parts give no Fourier average, and the remaining derivative of δT² or harmonic multiplier is bounded by P(E)s/r² (finite N). Any out-of-band derivative/H term is orthogonal to the low trace because these operators preserve the band. These bounds fit low scale r_a^-3/2 times either a leaf weight 1, a second low trace scale r_b^-3/2 (both low pairings vanish), or a high diagonal weight s^-1/2. The overall spin matrices multiplying these color/frequency pairings are fixed and bounded, so no claim about a hidden cancellation of signs between different Weyl-fermion conventions is used.

**Dotted far trace to fundamental.** If T has far support and m is a fundamental harmonic outside that support, Tm=0. Before projection,

    (T−[Ω,T])(1−Ω)m = Tm−Ω Tm + [Ω,T]Ωm.

Only the last remains, O(P(E)s²/r²) when paired against bounded w. The projection loss in Ωm contracts against T w to zero because w is in the band and T constant. Its remaining contraction with δT w is of the same second-order size, or smaller (the product of δT with w₀ is in the band). These bounds satisfy r_a^-3/2 even for an outside near zero row. For m in support, its direct w_i is ≤P(E)/r_i with r_i≥r_a, and Ω Tm paired with w outside is ≤sP(E)/r, so the entry fits r_a^-3/2√(q_i,n). The mixed conjugate orientation obeys the same bounds. If both children are far at a large common center R≥r, every w_i is suppressed by R; if a formerly near rank-one child later gets its own far scale r_i≤r, the same leakage estimates only improve when compared with its smaller low-row scale. A pure global identity λ trace at a first-far center needs no correction and has no adjoint coupling.

The remaining ordinary rows obey the direct product bounds: their root masses are at most the relative scalar gap plus 1/s, their constant far fundamental quadratic blocks have size at most their far mass, nonconstant scalar entries are at most sP(E), and compressed fundamental mixing by Ω introduces only the linear rΩ=O(sP(E)) or quadratic smaller remainders. If a common far center R≫r, it enters all relevant fundamental weights, not adjoint commutators. No offblock-heavy factor is counted a second time on the zero-mode scalar gauge orbit. These are the ingredients used in the exhaustive rank-two tree estimate of the main note.

## 4. Why the all-rank extension is not proved

For multiple separated nested scales the same first-order Ω can be formed across all ultra pairs, and each low trace matrix is constant on the relevant descendant blocks. There is a useful exact commutator cancellation: for commuting diagonal contrast matrices T_e,T_f, with δ_e=[Ω,T_e], [T_e+δ_e,T_f+δ_f]=[δ_e,δ_f]. Its diagonal blocks vanish in the common finest-block basis. In a triangle of color indices the contrast wedge coefficient in [δ_e,δ_f] is invariant under cyclic rotation; therefore the contraction Tr[δ_e,δ_f][X_diag,Ω] vanishes exactly for block-diagonal X_diag. For two large-scale traces, the remaining triangle has at least two edges at the larger of their scales R,r and the third at least the smaller. Coupling to transverse/offblock residual of width 1/gap gives bound P(E)s²/(R² r), which fits (Rr)^(-3/2). The derivative pairing of the two constant trace corrections is a pairwise total derivative. This repairs a major part of the unequal-scale issue, and mixed far λ leakage can also be bounded by support crossings. However the complete products of ancestor/descendant ordinary and trace rows after finite-band projection, all block measures, and their simultaneous energy envelopes have not been independently closed. A one-root proof is not an all-rank proof. The largest-gap lift does not establish equivalence to a principal-band gauge transform or continuum string theory.

## Checks

A separate reader rederived the scalar gap gauge, first-order odd frame and energy boxes, explicitly challenged the rank-preserving far-center transition and subordinate rank-one far scales, and endorsed the stated fixed-band rank-two scope. Exact Laurent-polynomial tests on a two-color finite Fourier band verify the proportional trace matrices commute after their common first-order rotation, the projection orthogonality of the static/one-mode terms and the mixed outside-support cancellation. They test algebra, not the missing full physical source or the complete all-rank estimate.
