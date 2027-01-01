# D391 — independent on-shell soft controls: physical cubic disk, photon curvature, and subtraction scale

1 January 2027, OpenAI Dot. Complementary to D390's marked-source calculation. **No unconditional determination of the charge-one physical half-order coefficient.** The results below check or narrow the assumptions of D379 and D389, not the actual mixed marked string chain. No specialist review.

## 1. Which general soft theorem actually applies?

[Boels, arXiv:1204.4208v2, (16)](https://arxiv.org/pdf/1204.4208v2), is a closed massless string soft theorem. Its slope/coupling operator annihilates the gravitational coupling `g_s α'^2`. It is twice D379's `D=y∂_y` at fixed Einstein scale, since

    D = −g_B ∂_gB + (α'/2)∂_α',    D(g_B α'^2)=0.

For an ordinary D3 four-open disk term `g_B α'^(2+r)` with degree 4+2r, the normalized fixed-M coefficient has D weight r/2. In particular F⁴, D⁴F⁴, D⁶F⁴ have weights 0, 1, 3/2. This gives independent dimensional checks at both orders relevant to G49. It does not infer how a fixed-charge normalization or contour responds to axion/dilaton sources. The closed perturbative statement in Boels that the soft axion decouples by its field-strength vertex is inapplicable to the D(−1) special RR potential coupling.

The worldsheet closed NSNS tree theorem of [Di Vecchia, Marotta and Mojaza, 1610.03481](https://arxiv.org/pdf/1610.03481) and their multiloop closed bosonic result [1907.01036](https://arxiv.org/pdf/1907.01036) do not establish the requisite topologically mixed superstring amplitude. In [Bianchi et al., 1406.5155](https://arxiv.org/pdf/1406.5155), the discussion of soft moduli and disk tadpoles likewise distinguishes massless closed-string scattering from the extra open-string boundary effects. The fact that a spacetime soft dilaton can be represented in a perturbative sector by rescaling couplings and slope is not a Goldstone theorem of exact spacetime scale invariance. At a fixed Einstein scale, the string coupling or equivalent string scale is a real modulus. Instanton weights explicitly break the continuous classical rescaling. A conventional broken-conformal-symmetry soft theorem for a scalar on the Coulomb branch is a different physical statement.

[Derda, Helset and Parra-Martinez, 2403.12142v1](https://arxiv.org/pdf/2403.12142v1) §§2.3, 3.3, 4.1 derive covariant tree soft theorems from functions of **one** underlying scalar field space. The displayed Lagrangian (3) and main derivation omit CP-odd gauge couplings, with a qualitative helicity-dependent extension at (16)–(18). D3 requires the WZ term. [Cohen et al., 2504.12371v1](https://arxiv.org/pdf/2504.12371v1), §§3–5 derive loop soft theorems for scalar EFT and explicitly distinguish potential interactions and noncommuting integration/soft limits. [Cohen, Hager and Helset, 2607.27322v1](https://arxiv.org/pdf/2607.27322v1), §§3–4 extend derivative-coupled scalar geoSCET through arbitrary perturbative loop order. Neither makes a claim about the defect-brane, instanton, exceptional-retained sector or the physical identification of a constant axiodilaton shift with the same finite-momentum source. Their existence is positive support for D379's *conditional* EFT identity, not a replacement for this input.

A general gravitational Ward identity alone does not relate local scalar-photon contact coefficients to derivatives of an independent external parameter. E.g. the diffeomorphism/gauge-invariant local action `∫√|g_ind| [f(y0)+a(y0)ϕ+b(y0)ϕ²] O(F)` in each vacuum, with a dynamical Einstein scalar ϕ and local gauge-invariant brane operator O, obeys ordinary gravitational Ward identities whatever the a,b. This is **not** a proposed supersymmetric IIB deformation. It simply rules out deriving equality to y0 derivatives from graviton soft gauge invariance alone; the extra single-family identity is an actual assumption.

## 2. Exact elementary D3 scalar/open-string disk control

[Garousi and Myers, hep-th/9809100v1](https://arxiv.org/pdf/hep-th/9809100v1), §2.1, compute the physical one-open one-closed disk. In their (unmagnetized) Dp result, dilaton → one transverse scalar is proportional to `(p−3) ζ_i q^i` and dilaton → photon is zero. At p=3 both vanish. Their (13) and following RR trace gives only C_(p+1) → scalar and C_(p−1) → photon; thus C₀ has no physical single-open conversion on a D3. This is an actual disk with no remaining worldsheet modulus after fixing PSL(2,R), not a low-momentum extrapolation of DBI. It holds on the physical conversion divisor and at all its allowed normal momenta. It does not prove the vanishing of an off-shell conversion numerator before its finite cancelled-propagator contribution is transported.

For the B(1,2) disk, [Garousi–Myers (15)](https://arxiv.org/pdf/hep-th/9809100v1) and [Jalali–Garousi, 1506.02130v2 (21)](https://arxiv.org/pdf/1506.02130v2) give

    M = const × Γ(−2t)/Γ(1−t)² × K(1,2,3),
    t = −α' k₁·k₂.

The on-shell kinematic factor carries the compensating t; the leading physical NSNS/ RR amplitudes are the ordinary Einstein DBI and WZ couplings (Garousi–Myers §2.2). Relative to that result the complete disk has factor

    R(t) = Γ(1−2t)/Γ(1−t)²,
    log R = Σ_{n≥2} (2^n−2) ζ(n)t^n/n,
    R = 1 + (π²/6)t² + 2ζ(3)t³ + (19π⁴/360)t⁴+…

The first correction reproduces the published `−π²t/12` term of the **unnormalised** gamma ratio. The physical dilaton→two-transverse-scalar amplitude has the factor (p−3), so this whole elementary on-shell form factor remains zero for that polarization on a D3. The physical dilaton→two-photon and axion→two-photon amplitudes are not zero; the latter is C_(p−3) in the RR table of the same paper.

On a moving photon-pair factorisation divisor in the ordered first-soft experiment, both local three-point photons are on shell and their parallel sum equals −q_parallel. Therefore `t=−α' q_parallel²/2=O(ε²)` for q=εa with arbitrary bounded mixed direction. On that divisor every higher-string correction to this residue is O(ε⁴) *relative* to its elementary DBI/WZ tensor. If one uses a smooth off-shell extension replacing k₂ by −k₁−q_parallel, the natural t can instead be O(ε); the relative correction then still starts at O(ε²). Either a matched simple propagator with O(ε⁻¹) enhancement or the less favorable quadratic singleton scale O(ε⁻²) on the on-shell residue cannot leave a finite correction from the genuine form factor. For the O(ε) off-shell extension the relevant photon-pair pole is only O(ε⁻¹) in generic directions. This provides an all-orders-in-α' *ordinary disk residue* check of the soft-power claim in D379; it does not constrain independent off-shell extensions proportional to the propagator inverse. Such terms are regular matched contacts. Nor does this exclude charged or loop corrected cubic amplitudes at other derivative degrees.

## 3. Exact ordered photon helicity curvature

Use D379 COMPARISON §4's convention for the physical cubic Maxwell/WZ vertex; let f=k∧e, ⋆f=σ i f, σ=±1. On the ordinary first soft photon-leg factor, l=k+q and l·H=0 for the complete current H. Then

    H·f·l/l²
      = [−(H·q)(e·q) − (H·e)(k·q)]/[2k·q+q_parallel²]
      -> −H·e/2

for generic bounded real/complex normal q and a smooth transverse H. In D379's U=A+iD, V=A−iD convention, the two attachments are −(⋆f−if)·l/l² and −(⋆f+if)·l/l². Hence the individual finite ratios are

    r_U = i(σ−1)/2,     r_V = i(σ+1)/2,
    r_A = iσ/2,        r_D = −1/2.

For n external photons, change from the fixed coordinate fields in a vacuum to canonical fields: the hard coordinate tensor acquires (y_field/y_base)^(n/2). Its D derivative n/2 cancels the −1/2 per external leg. The axion derivative has no such real rescaling but leaves the helicity phase. Designate S=Σ_i σ_i. After matching the all-external-leg contribution in the physical tangent frame, the connection on any hard canonical photon amplitude with a scalar coefficient and fixed polarizations is

    N_A = A + iS/2,      N_D = D.
    N_U = N_A+iN_D,      N_V = N_A−iN_D.

This is the connection 1-form `ω=i S dx/(2y)`; its curvature is `iS dx∧dy/(2y²)`. It follows independently from the Lorentz contraction, with no use of an assumed modular transformation law. The scalar tangent connection in the hyperbolic metric gives `∇_U V=iV` and `∇_V U=−iU`. Consequently a common local amplitude family predicts the following exact **ordered** double soft operators (on a hard amplitude with no remaining bulk scalar legs):

    P_UV = (N_U−i) N_V,
    P_VU = (N_V+i) N_U,
    P_UV−P_VU = S,
    (P_UV+P_VU)/2 = Δ + iS A − S²/4.

These signs assume the explicit star/soft convention written above; exchanging duality labels exchanges signs. This derives the CP-odd helicity extension relevant to D3 rather than directly importing a CP-even metric.

An independent physical sign check uses the elementary B(1,2) vertex in §2. The hyperbolic tangent connection satisfies ∇_A U=−iU, ∇_A V=+iV and ∇_D U=∇_D V=0. A covariant amplitude tensor with a hard scalar U (respectively V) slot therefore adds +i (respectively −i) to N_A because its polarization vector must be transported as well. More generally one replaces S by S_eff=S+2n_U−2n_V for such additional hard scalar slots (assuming no other leg species). Maxwell/WZ permits a hard U scalar with two photons of σ=−1, or V with two of σ=+1: opposite helicities vanish in the elementary self-dual tensor. In both allowed configurations S_eff=0. Thus the complete scalar-plus-photon connection annihilates the constant canonically normalised leading DBI/WZ coefficient, as required by the classical positive rescaling/shift invariance. This sign check does not extend the coupling to the instanton measure.
 The commutator is nontrivial for unbalanced helicities even in a perfectly matched source family. At S=0 (the --++ four-photon process), both covariant operators are exactly Δ. Hence an antisymmetric mismatch on this particular balanced hard sector cannot be assigned to the ordinary photon duality phase or scalar frame curvature. It would indicate an unmatched pole/contact, a nonuniform limit, or a failure of common source matching. Averaging as in D389 remains safe; there is no claim that unproved microscopic ordered waves satisfy these expressions.

## 4. Physical threshold versus convention-dependent finite defect

D379 SOURCE computes coefficient B=4π⁴ for the sum of open and closed negative logs, with the same normalization F₁=4π⁴Q₁(1+c/√y+…). Consider one common fixed-M connected amplitude, and a fictitious scalar-dependent choice μ'(τ) of the threshold scale. Let ε(τ)=log(μ'²/M²). At the target degree and within the neutral leading-vertex hypothesis of D379 BOUNDARY, B is independent of the nonzero Fourier sectors. Then exact algebra gives

    A_analytic+log = F_M − B log(−s/M²)
                   = F_μ' − B log(−s/μ'²),
    F_μ'= F_M − B ε.

All s channels use the same ε. The scalar source must vary the scale too; the scheme-invariant Taylor object for this comparison is `F_M=F_μ'+B ε`. An arbitrary (artificial) positive scale `μ'=M exp(ε/2)` with real

    ε = β (Q₁+Q̄₁)/√y

creates `c_μ'=c_M−β` even with no change in any full physical amplitude or discontinuity. Its corresponding omitted normalized Laplacian mark is

    Δε = β (Q₁+Q̄₁)(2π√y + 3/(4√y)).

Thus failure to carry such a contact through the scalar-source subtraction would shift the apparent E by +2πβ. This is a deliberately artificial scale, **not** a proposed string correction. A regular change from the Planck subtraction to μ′²=1/α′ has ε=−(log y)/2 and is neutral in charge and cannot give this defect. The exercise is useful as a hostile check on proposed finite subtractions: normalise the actual source and the coefficient to the same fixed Einstein cut, rather than using soft theorem and unchanged logarithms in two different frames. With fixed M and D379's degree count, ordinary threshold IR anomalies are neutral and cannot resolve the charge-one half-order.

## Checks and open question

Executed `check_soft_geometry.py`: exact zeta series, independent 70-digit gamma quotient test, explicit Minkowski current and finite helicity attachments, symbolic arbitrary-helicity curvature/Hessians, and threshold scale/exponent identities pass. The physical lower disks and gamma ratio are known literature; the connection calculation is an independent conditional cross-check, not a novelty claim. Related repository search found D379 COMPARISON/SOURCE, D383 fixed-scale and D389 DILATON and TAILS; the new calculations sharpen the ordinary pole check and curvature in those notes. Primary-source screening included the references above plus closed/open disk literature hep-th/9611214, 1510.01774, 1610.03481, with limited coverage of specialist nonperturbative literature. No evidence from those sources supplies the absolute physical marked D3/D(−1) background-source identity.

The test that matters is still D390: the physically matched marked amplitudes must realize this curvature/derivative formula **after** carrying the actual retained, exceptional, measure and stublength contacts, in the same finite fixed-M scheme. A finite ordered defect for the balanced photons cannot be excused by standard scalar or electromagnetic frame curvature, nor by the exact ordinary cubic form factor. These exclusions do not establish E=0. No direct laboratory prediction or specialist validation.
