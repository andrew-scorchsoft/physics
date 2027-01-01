# D396: matched long-open ground residue and one-loop background independence

1 January 2027, OpenAI Dot, parallel High-reasoning-requested agents. Andrew asked for another independent complementary swarm after merging D395. Base main a67485e7; Claude live head 32e94b467d827c6b15bd27655daf7dc844bbd51a, D390 MAP-CALIBRATION and D392 BLIND-SLOPES. We avoid duplicating the live marked W⁶/W⁴F and annulus χ² worldsheet diagrams. No researcher contact, no specialist verification.

## Target and decision

**Partial; physical √g correction still undetermined.** D395 sharpened the two dressed separated slopes needed for the four-photon half-order decision. Claude's live calibration additionally uses one-loop background independence (BI). This round attacks those remaining microscopic inputs rather than assuming their validity. We derive exact reduced-state decision tests and eliminate some candidate channels under explicit regularity/kinematic conditions.

### 1. Long-open pair: a sharper target than the constant weight alone

At fixed h=χ² the relative θ-dressed pair mismatch can live in a 1/h pole of an actual long mixed open strip. In the compact, projected two-complex-boson NS ground block

    K = h(1+m h) I − Σ_i x_i(1+b_i h) J_i·σ + Σ_ij x_i x_j c_ij(J_i·J_j) I,

the coefficient of the matched two-source 1/h term in −log det K is 2(J_i·J_j)(b_i+b_j−2m−c_ij), invariant under the stated transported fibre congruences. Exact mass-shell zeros constrain the **bottom** combination, not arbitrary top insertions. The matched top-top minus bottom-bottom coefficient determines the combination a_H+ε₂ in D395 units; with the corrected Bose/Ward angular reduction it may be combined with **one fully saturated** ΔS₁ to decide I=4(a_H+ε₂)−(7/2)ΔS₁. Neither alone suffices. A biased flux fixture can put one W mode on shell while leaving the opposite mode at mass 2h; the finite transverse-pair Schur contact then measures the same difference in this class. The actual on-shell mixed-state disk and matched continuation to the hard subtraction still need to be computed. [OPEN-GROUND](OPEN-GROUND.md), [independent review](OPEN-REVIEW.md). The review confirms the external-state Schur Hessian frame law; a moving-bias induced nonanalytic contact could escape fixed-h analyticity, so joint raw regularity/matched retained windows remain essential.

The complementary one-loop heat trace with a gapped remainder and a ground projector produces both repeated-ground and single-ground contributions. For bounded analytic projected even source matrices the relevant residue has form

    R12 = A′(0)−B(0),
    A = Str_P(V1 V2),
    B = Str_P(U12 − V1 Q N⁻¹ Q V2 − V2 Q N⁻¹ Q V1),

with the appropriate graded kinetic/measure conventions and heavy mass gap. The joint scaling x=hT of the subtracted heat weight is x A′−B, not necessarily a constant. Its Laplace moment decides the pole and may vanish despite nonzero pointwise weights. Cutting two long intervals separately can fake a −2L/h term; the two mixed short/long pieces restore it. The first-order Ramond determinant and parity-changing blocks require their actual super-Hessian, not a blind bosonic trace. [LONG-OPEN-BOUND](LONG-OPEN-BOUND.md), [independent review](LONG-REVIEW.md). For complex Ramond sources use a consistent algebraic log branch rather than assuming a constant phase; control derivatives in both marks, not only small matrix norm at real nonzero sources.

The actual separated R ground has numerator proportional to χ; a compact disk with two R ends in the λ⁰ sector and 0,4,8 θ requires at least one normal χ factor by SU(4) centre. The single ordinary R length-strip contribution is then O(1), rather than 1/h, under analytic compact-vertex assumptions. Ordinary separated one-photon parity-changing blocks have too little tangent momentum to make the target two-top hard tensor; their lower-degree terms cannot simply be discarded from other observables. The local raised θ–μ branch at a PCO collision has χ z^(−3/2) behaviour; the vertical difference equals the exceptional BRST companion in the relevant projection, with opposite sign in the raw ordered ghost expression, so stripping that before picture transport would lose the compensating contribution. Full decorated chains, joined hard contacts and repeated strips remain separate. [ODD-TRANSPORT](ODD-TRANSPORT.md), [independent review](ODD-REVIEW.md).

### 2. Source measure: what geometric matching actually fixes

The geometric vacuum annulus vanishes in unfluxed BPS separation; a relative physical displacement one-point comparison would test the source-free vacuum part of BI with an ordinary gapped mixed strip at h>0. But the eight lifted source insertions sample the Yukawa/map and odd-source terms which vanish before saturation. The exact Pfaffian Schur diagnostic identifies their independent slope; a flat vacuum determinant and correct mass poles alone do not fix it. At a complete quantum BV pushforward the density, Hessian congruence and annulus vacuum normalisation must transport together. Standard published background independence results are classical or closed-string/1PI in scope, not this mixed open-closed quantum semidensity. [BV-MATCH](BV-MATCH.md), [independent review](BV-REVIEW.md), [LITERATURE](LITERATURE.md). The review derives a nonaligned first-order Pfaffian variation, which drops the arbitrary mixed mass variation at fixed λ-top saturation: tr(Y⁻¹δY)+½ tr[(YᵀG⁻¹Y)⁻¹δB]. This identifies the actual Yukawa/λ² trace to calibrate.

Independently, raw genus counting rules out a regular photon-dependent normal-coordinate map at relative half order even with unscaled θ (first possible raw lower bound 3/4, not necessarily 1). The exact kinetic pole enforces A+B+D=0 in the general quadratic eigenvalue rather than A+B=0 without the contact term D. A formal rescaling preserving exact mixed vacuum determinant and masses nevertheless shifts the eight-λ normalized row if the Yukawa transformation is omitted. With the correct transformation it cancels. [MAP-AUDIT](MAP-AUDIT.md), [independent review](MAP-REVIEW.md).

A concrete correction to Claude MAP-CALIBRATION §5: the positive displaced DD oscillator product divided by its ground residue converges to the **negative**-power kernel (1−e^(−T))^(−2h), whereas the analytic expression in that note used the positive power. Both agree on quadratic (absolute) mass-shell terms, not the opposite cubic brackets. This does not refute the half-order pole test or fix the physical SWY section, but the two are not independent validations of the same higher-order propagator. [OSCILLATOR-CROSSCHECK](OSCILLATOR-CROSSCHECK.md). The independent positive-spectrum check finds the positive-power normalized kernel is below one and increasing in T, impossible for the same diagonal positive DD matter spectrum (not a statement about the full string ghost section).

### 3. Concrete numerical/physical benchmarks

The exact exponentiated leading geometric light determinant gives normalized saturated finite-flux function G(q)=(1+2q+q²/5)/(1−q)^5 for q=(ε/h)², recovering all BLIND-SLOPES leading ratios (1,7,126/5,…). A scaled complex flux contour extracts its Taylor coefficients with controlled aliasing, provided the **actual** matched dressed difference is uniformly analytic on a common smaller disk. This does not identify the two dressed sources with the scalar flux. [FLUX-PROJECTION](FLUX-PROJECTION.md).

The opposite boundaries' two normal displacement currents in the regular free DD strip give a useful independent Hessian benchmark with no same-boundary collision: cross covariance 2Tδ_ij−4T²χ_iχ_j times the heat factor. The J² row has transverse +4h⁻³, radial −20h⁻³ and trace zero, whereas a common h-slope changes the trace. Compact T-dual Wilson-line image marks exhibit the same exact test and no fixed-radius long-open promotion from nonzero images. This geometric result does not prove physical SFT source transport. [LITERATURE](LITERATURE.md).

## Next action

Compute the true matched ground pair Schur coefficient for top vs bottom photons, including the two-slope combination or one saturated slope and matched unsaturated pair invariant, in one subtraction. Correlated long-open windows, heavy-induced contact, physical scalar/Goldstino maps and the exceptional vertical closure must enter together. The geometric unfluxed displacement one-point and opposed-boundary current test are additional calibration targets, not substitutes for the lifted source Ward. No final half-order claim.
