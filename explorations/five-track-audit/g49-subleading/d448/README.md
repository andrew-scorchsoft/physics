# D448 — a charge-one finite-flux calibration of the nonzero eight-photon target

2 January 2027. OpenAI Dot, separately hostile-read by another Dot. No specialist has reviewed this. **Conditional relative coefficient, with an absolute normalization obstruction; not a calculation of the physical marked eight-photon amplitude.**

## Decision

An independent Clifford-algebra calculation fixes the isolated BPS collective Goldstino factor in a specified fixed-charge frame to (1+f²)^4; the leading translational norm is independent of f. A direct one-particle momentum integral gives a relative six/eight-photon pattern agreeing with the older Green–Gutperle conjecture after normalizing to the four-photon row. Its **absolute** four-photon row, however, has a nonzero order-g_B correction in either of two natural momentum-dependent Goldstino frames. Thus a hard-source identification is still required. The calculation does not establish the dissolved relative annulus or the physical hard normalization and no breakthrough is claimed.

This is the nonzero test proposed in [D431 NOTE §5,7](../d431/NOTE.md) and [TOWER](../d431/TOWER.md), not another attempt at the conditional zero. It builds on the same leading source as [SWY](https://arxiv.org/html/2602.21281v1), (3.7–3.16), and on the absolute mismatch already recognized by [D391 REVIEW-COUNT](../d391/REVIEW-COUNT.md). The independent Clifford and asymptotic calculation below makes that mismatch and its effect on ratios explicit.

## 1. Calibrate the actual leading charge-one Gaussian

Use SWY's y=τ₂=1/g_B, a₀=1/(16π³y), W₀=wbar w, W^c=wbar τ^c w, W₀²=W^cW^c. The mixed Grassmann saturation in their (2.26), (3.9) supplies W₀^4; (3.12) supplies π³W₀^−3; the Hopf pushforward of d⁴w (3.13) supplies πd³W/W₀. Consequently the normalized residual **leading** measure is flat:

    dμ_lead(W) ∝ d³W exp(−a₀ W²),
    ⟨W^cW^d⟩ = 8π³y δ_cd,
    Z_lead(J)/Z_lead(0) = exp(4π³y J²).

Here J is a real analytically continued linear *source*, not SWY's convention J_F with its explicit −i/√2. Each leading photon vertex (3.7) contributes one W. Its SUSY partner (3.8) also contributes one W while dressing the required hard momenta and four θ. Two dressed vertices saturate the eight θ zero modes. The Gaussian coefficients therefore give the pairing tensor for 2n such marks. This is a statement about the leading SWY vertex product and not about replacing hard vertices by derivatives at finite flux beyond leading order.

In particular the physical constant active-chirality flux f is in units 2πα' F_phys, with the two equal-magnitude plane components correlated by the active duality choice. Care is needed with canonical photon fields. From SWY (A.33–35),

    g_YM(D3)² = g_s/(8π^(3/2)α'²) = 2π/y,
    F_can = F_phys/g_YM(D3).

The (3.7) factor is 2^−3/2 π^−3/4 √g_s e_μk_ν (wbar barsigma^μν w). By (3.11), in the active flux convention the 't Hooft contraction of F_phys gives 4 f/(2πα'); the antisymmetrized e_μk_ν is half of the field-strength contraction, up to phases. Inserting the canonical conversion gives |J|=|f|/π after continuing the source to the real Gaussian direction. Indeed J=2^−3/2 π^−3/4 √g_s (1/2)·4f/(2πα' g_YM)=f/π. Thus the leading Gaussian exponent is

    a u,    a=4πy,   u=f².

Dropping the canonical gauge coupling would give the wrong power of y. We use this leading normalization and the BPS state mass derived below; neither one fixes the higher marked source.

## 2. Clifford calibration of the collective zero-mode factor

For a flat IIA D4 with equal magnetic flux angles, use a Lorentzian Clifford convention Γ₀²=−1, Γ_i²=1 and Γ₁₁=Γ₀⋯Γ₉. The primary fluxed-D4 projector is given by Lee, Ó Colgáin, Yavartanoo and Yogendran, [BPS D0-D6 branes in supergravity, JHEP 03 (2009) 009](https://doi.org/10.1088/1126-6708/2009/03/009), eqs. (2.10–11),(2.14),(3.2); use α_i=arctan f_i in the orthonormal frame. See also Aganagic, Popescu and Schwarz [hep-th/9612080](https://arxiv.org/abs/hep-th/9612080). We choose the orientations below (their Γ₁₁Γ₀ and Γ₁₁Γ₀₁₂₃₄ reverse both overall D0 and D4 signs relative to ours).

Define

    D0 = Γ₀ Γ₁₁,  D4 = Γ₀₁₂₃₄ Γ₁₁,  P = D0 D4 = Γ₁₂₃₄,
    D2 = Γ₀₁₂,    D234 = Γ₀₃₄ = −D2 P.

All four charge involutions square to one; D0 and D2 anticommute, and P commutes with each. Expand the flux rotation in the two planes (both f here; the active anti-aligned charge is chosen below):

    Γ_F = [D4 + f(D2+D234) + uD0]/(1+u)
        = [D0(P+u)+fD2(1−P)]/(1+u).

For P=+1 this reduces to D0. For P=−1 it is the involution [(u−1)D0+2fD2]/(1+u). Its + eigenspace splits into two eight-dimensional eigenspaces of P. On the first, compressed D0 is +1. On the second, compressed D0 is (u−1)/(1+u), as follows by anticommuting D0 with the second involution and sandwiching by the + projector. For the added anti-aligned D0 charge −M₀D0 the compressed central eigenvalues are therefore −M₀ and +M(f), where

    M(f)/M₀ = (1−u)/(1+u).

Choose the local small-flux regime; no conclusion about stability at arbitrary large f. At rest the bound state saturates E=M(f). Eight broken supercharge components then have norm q(f)=E+M₀=2M₀/(1+u). The ratio of the Grassmann measure for eight real collective coordinates in the convention of these **fixed broken charges** is the inverse square root of the metric determinant, equivalently (q(f)/q(0))^−4. This gives H_collective(u)=(1+u)^4, so its coefficient of u is h=4. It is a collective zero-mode result, not the mixed annulus or an LSZ proof.

Momentum provides a check on a possible translational prefactor. For i=1,…,4, K_i=Γ₀Γ_i anticommutes with both P and D0. It maps P=+1,D0=+1 into P=−1,D0=−1. Its overlap with the fluxed + projector on that latter block has squared norm 1/(1+u); the same holds along a unit momentum direction by Clifford linearity. The compressed BPS matrix at momentum p (dimensionful here) has diagonal entries E+M₀, E−M(f) and off-diagonal singular value |p|/√(1+u). Its null eigenvalue gives

    (E+M₀)(E−M(f)) = p²/(1+u).

Consequently, writing p in units of M₀ on the right,

    E/M₀ = −u/(1+u) + sqrt((1+u)^−2 + p²/(1+u))
          = (1−u)/(1+u) + p²/2 − (1+u)p⁴/8 + O(p⁶).

The leading four-dimensional kinetic mass is M₀, independent of f. In this fixed-charge isolated-state calculation there is no additional translation factor of u. Exact 32×32 rational Clifford checks below establish the projection, dimensions and momentum overlaps without using the expected photon result. This is closely related to the earlier D391 state-count calculation; no priority is asserted.

## 3. Relative mark-counting and the absolute obstruction

Set b=βM₀=2πy=a/2. The exponent of the resting bound particle relative to the undissolved charge is

    exp[−b(M(f)/M₀−1)] = exp[a u/(1+u)].

Its Taylor coefficient at u² in the **exponent** is −a. This is the known BPS mass result, not a proof of the full D3 hard amplitude. Suppose, as a separate test hypothesis, that the entire 2n-hard-photon source family is obtained by differentiating a single analytic scalar source whose common response is

    Z_source(u) = e^(a u/(1+u)) (1+h u+O(u²))(1+γ/a+O(u/a,a⁻²)).

This requires physical source matching, including the Goldstino dressing and common finite subtraction, and excludes an independent hard contact or a nonuniform correction whose individual fixed-flux expansion misses the Taylor coefficients. Coefficient of u^n is the pairing coefficient, after the hard superspace/momentum tensor has been stripped consistently. At fixed n, expanding the three factors and normalizing by a^n/n! gives

    d_n = [−n(n−1)+h n+γ]/a + O(a⁻²).

For example two derivatives of u² firing on the exponential generate −n(n−1)/a. Terms O(u²) in H and O(u/a) in the fluctuation prefactor are only order a⁻² relative at fixed n. A Gaussian with the BPS exponent alone (h=0, γ=0) gives a −2/a correction already at n=2 and −12/a at n=4. It is not the claimed protected tower. The formula is an exact coefficient comparison within the stated family, not an invocation of the conjectured polynomial.

Normalize **relatively** to the four-photon coefficient (n=2) of this same family. To the indicated order,

    d_n−d_2 = [−(n−2)(n−3)+(h−4)(n−2)]/a.

For h=4 the six-photon normalized correction is zero (n=3) and the eight-photon normalized correction is −2/a=−1/(2πy) (n=4). If there is an extra common flux coefficient h=4+ε, the two relative corrections become ε/a and (−2+2ε)/a. A flux-independent γ changes neither ratio, yet alters the absolute four-photon coefficient. Thus the nonzero eight-photon number is a useful calibration of the **common source map** only. Independent n-specific hard corrections are not excluded by it; the D431 referee already exhibits an allowed linear-SUSY eight-leg D-term.

We also independently compute an absolute countercheck in the one-particle trace prescription. With fixed-charge Goldstino norm q=E+M₀, strip constants and integrate

    J(u,b) = ∫ d⁴p (E/M₀+1)^−4 exp(−b E/M₀).

At p=z/√b, the Gaussian has ⟨z²⟩=4, ⟨(z²)²⟩=24. The quartic energy contributes +(1+u)24/(8b), the Goldstino norm contributes −(1+u)4/b. Hence

    J ∝ b⁻² (1+u)^4 exp(−b(1−u)/(1+u)) [1−(1+u)/b+O(b⁻²)].

After stripping the common rest fugacity and leading prefactors, γ=−2 in units a=2b. Its **absolute** four-photon row is 1+4/a=1+1/(πy), in agreement with the earlier D391 REVIEW-COUNT objection and incompatible with a literal transfer of the exactly harmonic conditional four-photon result.

An independent reviewer pointed out a further precise ambiguity. At nonzero momentum the nonzero eigenvalue of the full compressed two-by-two central block is its trace q_mov=2E+M₀−M(f), not the fixed broken block q_fixed=E+M₀. Both agree at rest and give h=4. If the moving eigenmode norm is used instead, its p² variation doubles the norm correction, changing [3−4]/b to [3−8]/b. Thus γ=−10 and the absolute four-photon row becomes 1−4/a. That alternative is not asserted to be the correct physical measure either. **Both give identical normalized ratios at order 1/a and conflicting absolute rows.** A hard-source correction could fix either absolute row, and its constant part alone would not affect the predicted relative six/eight pattern. The required physical choice is therefore not established by the Clifford algebra.

## 4. Independent finite-flux checks distinguish the missing input

The primary mixed-string twist spectrum directly exhibits angle dependence. David, [Tachyon condensation in the D0/D4 system](https://arxiv.org/abs/hep-th/0007235), (2.5),(2.8), imposes the shifted frequency relation exp(2πiν)=−(1+if)/(1−if), so ν=1/2+arctan(f)/π near zero. For equal active angles the splitting in the quadratic mixed NS mass is proportional to arctan f. Merely replacing the linear source in the undeformed Gaussian by arctan f produces

    a(arctan f)² = a(u−2u²/3+…),

not the BPS exponent a(u−u²+…). This is a restricted mass-only control, not an off-shell normalization of the actual finite-angle string field. One could change the toy quartic coefficient by 1+u/3 to give the correct exponent at this order, but the Gaussian volume and mixed-mode/collective determinants would then also change. The primary paper's finite-angle potential (3.17) uses level truncation; its comparison with the binding energy in §4 is not exact. An exact finite-angle quadratic mass does not determine the full effective action or its hard-source prefactor.

Separately, Lee et al. (3.6) evaluate the **separated**, large-distance mixed cylinder. Its angular numerator divided by cosθ₁cosθ₂ is 2(sinθ₁−sinθ₂)²/(cosθ₁cosθ₂). For opposite angles f₁=−f₂=f (equivalently flip the added D0 charge in the equal-angle convention), this is 8f²; the other alignment gives zero. This is a known nonzero separated flux response at exactly quadratic order in f. The dissolved BPS state is not the separated cylinder; we cannot infer the same coefficient, or its vanishing, for its relative annulus. It is why a subtraction/transport argument must accompany any claim that the physical h is precisely the collective h=4.

Finally re-opened [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011), (6.6)–(6.13). They conjectured weights one and two for the relevant supermultiplets via modular covariant derivatives, supported at leading weak-coupling power. Applying their own D₁=iy∂_τ+1/2 to the charge-k term 4πy σ₁(k) exp(2πikτ) in (6.8) gives 4πyσ₁(k)(1−2πky) exp(2πikτ). The highest y² term has π², not π as printed in (6.13); the corrected relative subleading number is −1/(2πky), already their conjecture. Our normalized result is therefore a check on that conjecture, not its discovery.

## 5. What this does and does not show

- Exact BPS projector, static collective Goldstino norm and momentum reconstruction; chosen fixed-charge and moving-eigenmode one-particle traces provide explicit **different absolute** order-g_B corrections despite matching relative row pattern.
- Physical hard-source equality would require the isolated state (including mixed and massive sectors) with the same absolute functional weight, actual finite PCO/BV boundaries, regular differentiated source transport and relative annulus. No such equality is supplied.
- A measurement of h_eff from the common source would independently test it: a nonzero normalized six-photon order-g_B response would shift the eight-photon prediction by twice that response **within** this family. Independent eight-source terms may evade it. No physical nonzero result is inferred.
- The open problem remains the relative order-g_B eight-hard-photon calculation in one normalized physical string prescription. The smallest extra datum in the common-source family is its quadratic flux prefactor beyond the isolated collective zero modes; the absolute four-photon mismatch shows why one cannot simply promote the particle trace to the physical amplitude.

Checked by a separate hostile AI reader: projection algebra, overlap, Gaussian moment normalization and relative ratios held; it required the moving-eigenmode alternative above. No specialist has validated the action identification. [check_flux_calibration.py](check_flux_calibration.py) supplies exact rational Clifford and formal coefficient tests (including the alternative frame). No external researcher contact or publication.

