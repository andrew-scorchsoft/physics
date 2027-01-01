# D396 — the projected long-open pair: one physical mixed-state test

1 January 2027, OpenAI Dot. **Partial/conditional physical diagnostic, exact algebra and momentum exclusion, not a numerical evaluation of the full dressed disk.** This targets the constant long-open weight identified by D395 SUPER-REVIEW, separately from Claude's mixed marked vertices and annulus χ² calculation.

The aim is to decide which part of the ground-sector contribution to the corrected D390 invariant can actually be fixed by a physical amplitude. Failure conditions: an allowed ground channel with the target derivative degree outside the projected calculation, a noninvariant isolated-contact prescription, or an unavailable on-shell configuration. Do not infer a vanishing physical term from a bare spectrum or an on-shell contour at a singular degeneration alone.

Primary sources read: [SWY v1](https://arxiv.org/html/2602.21281v1), (2.12), (2.14–21), (3.5–8) and Appendix B; [Green–Gutperle v2](https://arxiv.org/pdf/hep-th/0002011v2), (3.25–26), (4.1–10), (4.13–17), (4.18–20); [LSWY v3](https://arxiv.org/html/1503.02077v3), §2. Repo searches `tools/related.py 'dressed photon'` and `'mixed ground'` returned the D372 actual NS two-current sew, D388 real wave source and D347/D395 pole gap; D313 RF2 §3 is the analytic two-dotted-photon disk with a retained ground pole. D390 MAP-CALIBRATION at 32e94b46 independently gives the bare exact spectrum and excludes source-dependent collective-coordinate shifts at this grade under BI and genus counting. No priority claim for Schur complements or spinor counting.

## 1. Actual light state and the target local degree

The retained mixed NS ground is a two-dimensional dotted doublet w. The mixed Ramond ground is the chiral SU(4) four μ. SWY's conjugate Chan–Paton orientations have the *same* chiral type, and their quadratic kernels at positive h=χ² are hI and an alternating matrix H(χ), with H² proportional to h, so the inverses have orders h⁻¹ and h⁻¹/². There is no mixed analogue of the pure-DD exceptional ξ state in their retained ground gauge (2.14–16). The λ⁰ geometric W² single-photon coupling is the SWY (3.7) triplet. Equation (3.8) is its top-photon θ⁴ image.

For a regular one-photon local vertex, use massless tangent momentum k=λ_spinor λ̃_spinor (not the lifted instanton λ mode). All undotted/dotted spinors belonging to that photon are proportional to the corresponding single spinor, even after adding momenta. Two of the identical spinors cannot be contracted through epsilon. Therefore an NS–NS mixed pair can take at most two dotted spinors, NS–R at most one, and R–R none. No missing tangent momentum is available from χ or the mixed propagator: the D-instanton and D3 have ND tangent coordinates, with no shared tangential momentum zero mode on the stretched string. With top little-group difference L−R=+2 and bottom −2 this gives

| ground one-photon vertex | minimal/maximal relevant numerator on a top photon | momentum degree | on a bottom photon |
|---|---|---:|---|
| NS-triplet | λ_spinor⁴ λ̃_spinor² | 3 | degree 1, two dotted |
| NS-singlet or R–R | λ_spinor² | 1 | absent |
| NS–R | λ_spinor³ λ̃_spinor | 2 | absent |

This count concerns regular, separately local, single-photon vertices and the λ⁰ sector; a background flux tensor must count as an insertion and a resolved momentum-dependent joined pair is not one of these separate vertices. The leading allowed actual top superfield contains precisely different components: GG (4.6–10),(4.17) has the scalar Φ_AB (degree θ²), the gaugino Φ_A^(dotα) (degree θ³), and the dotted field Φ_mn (degree θ⁴). The quadratic scalar coupling χ−Φ_AB and shifted λ−Φ_A^(dotα) show why it would be wrong to discard all odd θ sectors merely by referring to a bosonic determinant. A product of two θ³ source couplings does not fill θ⁸. A hypothetical regular θ⁵χ over-dressing paired with θ³ would fill θ⁸, but each NS–R vertex still has degree 2, so the pair gives degree 4 instead of the needed 6 for two top photons at the D⁴F⁴/D²RF² derivative order. This is not one of the target terms. The same argument excludes separate R–R (θ²/θ⁶) and scalar NS-singlet products at the target degree. This is compatible with D394 PROMOTION's θ⁸ test: its dangerous joined **two**-photon singlet can carry both independent momenta and is not excluded by this single-photon tensor count.

For transparency, the script also checks a possible odd contraction changing individual θ degree, rather than relying on a verbal parity claim. Define q_A(k)=θ_α^A λ_spinor^α(k), T_A(k)=ε_ABCD q_B q_C q_D/3!. Let U^C(k)=Σ_D ε^(αβ)θ_α^C θ_β^D T_D(k), degree five. One may form the χ_AB U^B source: the SU(4) centre and Lorentz representations allow it. Under the actual SWY μ propagator, product H⁻¹χ is proportional to I, and the exterior pairing T_A(k_i) U^C(k_j) at θ⁸ is proportional to δ_A^C〈ij〉³ (coefficient −5 with the explicitly defined script monomial orientation). Dotted sewing supplies [ij]. An individual oriented contraction need not vanish. However, GG (4.10)'s two conjugate orientations use the **same** odd source shift; contracting the conjugate w and μ inverses gives the symmetric combined alternating⊗alternating tensor. Both odd orders then cancel identically. A hypothetical mismatched orientation for the degree-five source is not established to satisfy this, but even a nonzero result would have degree 4. The leading pure supersymmetry-pull chart makes the θ⁵ term zero (one external N=4 multiplet terminates after the fourth Q action); a source-dependent field map in the off-shell chart need not set its coefficient to zero individually. The precise requirement is that the projected physical contact/exchange plus its collective-coordinate transformation obey this orbit relation, not that an isolated raw SFT vertex has no higher θ. SWY (2.12) only identifies the picture-adjusted contour with physical on-shell insertions, so this remains an assumption for raw mixed states at h≠0.

A **joined** two-photon disk may have θ⁸ (two top) or θ⁴ (mixed top/bottom) and degree 6 or 4 respectively after the relevant angular projection. The corresponding full θ factor is a singlet, or at θ⁴ paired with the singlet saturation on the other top. For an R–R joined pair the two μ's have the same SU(4) chirality, so one needs at least a normal χ to make the alternating mass-like tensor; its product with H⁻¹ is bounded under the regular analytic hypotheses. A θ-even NS–R joined pair violates Grassmann parity. For an NS–NS joined pair at λ⁰ the triplet part traces to zero against h⁻¹I. Thus the regular potentially singular target within this **λ⁰ two-photon ground block** is the NS singlet contact plus the exchange of two separate triplet vertices. Nonuniform ordinary pole promotion, θ-dependent vacuum/source maps, extra connected λ-containing blocks, and all actual exceptional/vertical contacts remain outside this census.

## 2. A matched λ⁰ residue, not two isolated vertices

In common dimensionless separated units set A_i=J_i·σ for effective dotted photon triplets (θ⁴ singlet tensor stripped for tops), P=tr(A_i A_j)/2=J_i·J_j. Use labelled source variables x_i,x_j. A general regular NS kernel through the terms that can generate the linear h correction is, in exponent convention exp(−w†K w),

    K = h(1+m h)I
        − x_i(1+b_i h)A_i − x_j(1+b_j h)A_j
        + x_i x_j c_ij P I + ...

Here m is the common quadratic NS kinetic/measure chart factor, b_i is the one-photon NS coefficient at first order in h, and c_ij is the distinct labelled pair vertex coefficient (the source derivative of a quadratic coefficient, not the unlabelled coefficient). Any common density or Ramond-only vacuum factors do not alter the difference of the connected NS pair coefficients. All quantities are the effective local projected kernels after matching massive and auxiliary exchanges, **not** bare cubic or quartic vertices.

For this matrix the λ⁰ connected loop is −log det K. Direct differentiation gives h⁻² leading coefficient 2P and

    [x_i x_j] δ(−log det K) = 2P (b_i+b_j−2m−c_ij)/h.

The two terms are respectively two mixed propagators and one mixed propagator. This explains why even a matching on-shell h=0 two-photon contact alone is insufficient: an O(h) error in the one-photon vertex times two long mixed propagators gives precisely a constant-weight 1/h error. It is not excluded by a fixed-h pole check. The residue is invariant under the analytic fibre congruence generated by M=αh I+Σ β_i x_i A_i: (δm,δb_i,δb_j,δc_ij)=(2α,2α−2β_i,2α−2β_j,−2(β_i+β_j)); including the transported measure only changes the common determinant. The exact Pauli computation and symmetric nonparallel fixture are in the accompanying script. A raw heavy-complement contribution can be moved into this c without changing the matched residue.

For the bare geometric bottom flux spectrum, the physical NS zeros h±J of SWY's displaced w and the exact flux-angle kernel imply in this regular class

    K=(hI−J·σ)(1+z_h h+z_F J·σ+...).

Indeed m=z_h, b_i=z_h−z_F, c_ij=−2z_F for distinct pair derivatives, giving zero for the **combined** bottom-pair coefficient. D390 MAP-CALIBRATION supplies a direct bare spectrum and displaced disk check; it does not physically compute the starred dressed kernel. Leading physical bottom/top on-shell normalisation determines A_i but not the h coefficient b_t. Common m drops out when comparing the pair at identical separation; no assertion of BI for the full measure is made here. The combination is independent of any common finite w rescale. One still needs the top-pair correction.

**Relation to the D395 decision.** In the D395 notation the additional single-leg bosonic H source is a_H H times the top triplet, while ε₂ is the unlabelled top–top pair difference (its labelled derivative is 2ε₂P). Restoring the sign in exp(−w†K w), b_t−b_b=a_H and c_tt−c_bb=−2ε₂ in the common dimensionless slope convention; thus

    [ΔC_2^(λ⁰)]_(1/h)/(4P) = a_H+ε₂.

This is the λ⁰ matched pole invariant, not the whole D395 I. The λ-containing one-source correction b_odd (inverse-r after saturating) is invisible to it. Under the integrated Bose condition ε₂=2ε₁ in the D395 regular angular class,

    I = ε₂−b_odd−3a_H
      = 4(a_H+ε₂)−(7/2) ΔS₁.

Hence one λ⁸ saturated dressed row ΔS₁ **plus** the independent λ⁰ matched two-top pole test decides I within this class. Neither test alone does so. In particular b_odd is not fixed by bare spectrum or by a scalar contact. Without the Bose restriction one must also fix the mixed-pair angular dependence. This gives an alternative to computing both full starred slopes, without identifying a single raw contact as physical.

## 3. An on-shell biased-pole Schur test of the same residue

There is a way to compare exactly the dangerous contact/exchange combination without introducing a zero-momentum off-shell w external puncture. Work at positive small h, with a common infinitesimal constant dotted **bare** flux angle J0=h along σ_z. One retained NS state W+ is exactly massless (h−J0=0); the opposite W− has eigenvalue 2h. The exact angle rather than flux variable is used; tan(πJ)=πJ+O(J³), so their difference is too late for the finite constant under discussion. This W+ is an external physical mixed puncture, kept, not integrated out. One may approach the bias first from h>|J0|, then evaluate with the external massless state. No tachyon occurs in that approach. The finite opposite-state intermediate mode is to be summed with the local pair vertex.

Choose two independent *null complex* dotted triplets transverse to J0,

    A=σ_x+iσ_y, B=σ_x−iσ_y, A²=B²=0,
    P=tr(AB)/2=2.

Unlike real σ_x these are individually the rank-one triplets of on-shell dotted waves. Choose generic corresponding left spinors, so k_i·k_j is not assumed zero; strip the known top Grassmann factors and take the target homogeneous local momentum coefficient. For small same-duality constant flux the difference of the open metric from the flat one is quadratic in the flux (the symmetric inverse of η+F), so no independent kinematic linear shift arises from that metric. One still needs matched physical external vertices and the complete Ward for the **fluxed** background; a phase carrying additional momentum degree is not part of this target.

The W+ diagonal single-photon insertion vanishes by right-spin covariance because both probe triplets are transverse. Hence the same-state open pole has zero residue in this projected regular sector. The opposite-state intermediate kernel equals 2h(1+d h+...), where d is common. Off-diagonal source V_A=−(1+b h)A−u h[σ_z,A] can also include a local antisymmetric background/one-probe second derivative of the kernel. Top-top or bottom-bottom each use the same b,u for both probes. The symmetrised projected Schur Hessian is

    D_pair = c P − (V_A,+− V_B,−+ + V_B,+− V_A,−+)/(2h(1+d h)).

For these null triplets one ordering is nonzero; the opposite order coefficient vanishes (the polynomial expression keeps both). The commutator factors have opposite shifts because [σ_z,A]=+2A, [σ_z,B]=−2B, so u cancels through relative h even in this fixture. The common opposite-state calibration d cancels in the difference. Exactly,

    lim_(h→0) (D_tt−D_bb) = P[(c_tt−c_bb)−2(b_t−b_b)]
                           = −2P(a_H+ε₂).

The script computes this limit symbolically for the two null probes, with distinct arbitrary d and antisymmetric top/bottom perturbations. This directly extracts the same lambda-zero invariant up to its known sign and factor. The two fluxed disks need not be equivalent term by term in their light factorisation.

**Interpretation boundary.** This is an on-shell *test*, not a computation of the actual top disk. At fixed positive h a complete physical W+ external amplitude with two top photons has actual physical punctures. The leading geometric θ pull is valid for such punctures only if the transported charge and external NS mixed-state orbit are treated correctly in the **fluxed** boundary, and any extra Ward boundary term from their transformation is included. SWY (3.6–8) explicitly use a physical unfluxed leading W disk; their (2.12) caution means one cannot assume away the fluxed dressed PCO/contact issue. Also at the biased massless pole the possible intermediate W+ residue must be checked in the *complete* projected amplitude, not just its regular matrix ansatz, and any ordinary D3 massless poles (in a background flux a previously vanishing cubic need not vanish) must be subtracted with the same physical prescription before the local expansion. Massive, auxiliary ξ and ghost/vertical pieces must be included in the effective c, not set to zero. The R sector has no separate λ⁰ pole at this target degree under §1 assumptions. The h→0 limit of the matched two-physical-W disk at this bias requires controlling any singular dependence on J/h outside the local regular kernel class. It is narrower than a general off-shell BI proof but not established by the algebra.

If this physical top-top versus bottom-bottom Hessian is proved zero (or computed in a matched section) **and** the fully λ-saturated first dressed slope is known, the preceding formula would test I. The unfluxed two-dotted-photon finite remainder already calculated in D313 RF2 is a digamma plus stub constant; its bare coincidence does not decide the biased top comparison. We have neither proved the required on-shell fluxed contour identity nor evaluated all its decorated contacts. No claim that a physical 1/h mismatch survives, that the branch has established the full correction, or that a specialist has checked this. No empirical prediction follows from this restricted diagnostic.

Reproduce with `python -B check_open_ground.py`. The script checks the exterior odd source and two orderings, Pauli determinant and fibre invariance, the biased/null-probe Schur Hessian and exact relation to D395's two-row invariant. It does not simulate a worldsheet or use the known desired zero to fix an unknown coefficient.
