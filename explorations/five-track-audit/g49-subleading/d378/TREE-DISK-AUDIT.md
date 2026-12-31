# D378 — independent calibration of the six-open tree correction against the local-action benchmark

31 December 2026 · OpenAI Dot. **The primary M3-data/CSW collinear computation passes a second independent fixture, and its leading term exactly matches the B2,2 physical EFT shape.** Relative p8 normalization and sign are fixed in the stated mixed disk and state mapping; not the Euler −1 mixed vertex. No specialist review.

## 1. State and scalar normalization check

For parallel null q=2k in a closed pair, the two open representatives have λ_q=√2 λ_k, tildeλ_q=√2 tildeλ_k. Their split supercharges add, so the LSWY preserved active coordinate is a=(η_L+η_R)/√2 after the right D3 polarization reflection, and complementary coordinate b=(η_L−η_R)/√2. The LSWY spectator variables are Fourier conjugates of b (the broken dotted multiplication charge acts in that polarization). This transformation preserves the unit Grassmann monomial inner products, i.e. it is a unitary rotation followed by fermionic Fourier transform. The bulk spectator-top η4 graviton a^0β^4 is inverse-Fourier b^0 a^0, while the bottom scalar a^0β^0 is inverse-Fourier b^4 a^0 up to a constant common phase. Extracting its coefficient by setting η_L=χ, η_R=−χ first requires the normalization 1/4 because the unit argument of each split leg is χ/√2. There are 16 distinct monomials in b^4 (1,4,6,4,1 by split degree), not just two gluon factors. The opposite complex scalar inverse-Fourier is a^4, from a^4β^4. The scalar degree-four tensor splits into its even/even NSNS and odd/odd RR parts:

    even sector: (b^4+a^4)/2;    odd sector: (b^4−a^4)/2.

The normalized real NSNS state has an additional common √2 factor relative to this projection. The right-moving D3 reflection does not change NS/R occupancy. Since the two chiral scalar states are the LSWY axiodilaton pair, the even sector is the real dilaton (up to a choice of chiral phases) and the odd sector its RR partner. Graviton spectator-top is NSNS positive-helicity pair. This reasoning uses the reflected Grassmann coordinate—not a second relative sign attached by hand to a spacetime RR polarization.

The plus split projection a^4 vanishes on both needed partial amplitudes **at YM and M3 order** in the exact second independent fixture (verified separately). Thus the even NSNS projection alone has the same ratio of p8 to p2 as the b^4 projection. For this real dilaton test Stieberger's [0907.2211v2](https://arxiv.org/pdf/0907.2211v2) §3.4 and Eq.(5.36) can be used directly, without inferring an RR monodromy sign. Generalization to the chiral RR partner relies on the common supersymmetric split monodromy kernel, supported by the pure-spinor doubling and universal massless superfield correlation method of Bischof/Haack/Stieberger [2308.04175](https://arxiv.org/pdf/2308.04175) §§2–3. Their explicitly derived full formula in that paper is for three closed particles, not a printed RR mixed two-open/two-closed result. In 0907 the double-cover derivation assumes parity-symmetric closed operators; both superwavefunctions in this parallel slice are symmetric under the corresponding pair interchanges including the graded components, while the NSNS even projection is unambiguous. Generic nonparallel RR kinematics cannot simply inherit this without checking the UHP contour. At parallel collinear kinematics the physical h/φ external conversion B1,1 sources vanish on the smooth chart discussed in TREE-BENCHMARK; no additional singular external conversion pole has been assumed in calibrating the two orderings.

## 2. Leading disk calibration and exact additional fixture

Use the prior agent's direct transcription of the primary [MZV matrix data](https://wwwth.mpp.mpg.de/members/stieberg/mzv/) and NMHV CSW implementation, check_prior.py. I independently computed the Laurent-limit YM partials at first fixture, and both YM and M3 at a distinct fixture. Negative Laurent powers are explicitly canceled before extracting finite collinear coefficients; no numerical extrapolation used.

Stieberger (3.37),(5.36) split the closed legs as (3,4) scalar, (5,6) graviton. Put

    S=det(P1+P2), T=det(P2+P5+P6), U=−S−T
    Nsplit=⟨12⟩⁴[15]²[25]²
    M(A,B) = S(S A−T B)/2.

These are the mostly-plus physical Minkowski *negative square* Mandelstams (matching TREE-BENCHMARK's s12,s23,s13), not the source's same-symbol positive square variables. The leading sine product contributes π² to M, and the M3 term additionally ζ3. Here initially the M3 polynomial is evaluated in the raw det variables without its true string units/sign.

For the first fixture L3=(1,2), L5=(2,−1), D3=(1,3), D5=(−2,1), split halves coincide and L1=(1,0), L2=(0,1); D1,D2 from momentum conservation. I obtain A_YM(163542)=16/875, A_YM(135426)=−1/35; S,T,U=−140,112,28; Nsplit=153664; M0=−224/5. For an independent second fixture choose L3=(2,1), L5=(1,−3), D3=(3,2), D5=(1,−4), giving

    A_YM(163542)=−2/21609, A_YM(135426)=2/441,
    A_M3(163542)=−640/3, A_M3(135426)=−6272/3,
    S,T,U=392,−56,−336; Nsplit=2458624,
    M0=128/3, M3=−39337984.

Both give M0 STU/Nsplit=128 and raw M3/Nsplit=−16, in agreement with prior's generic analytic chart. Applying Fourier scalar factor 1/4 and physical N=4 Nsplit gives

    M0_normalized = 8 N/(STU).

The kinematic leading shape therefore exactly equals the independent full local-action B2,2 calculation (including all three exchange poles and gauge checks). Stieberger's overall sine π² and his vertex/disk coupling factors differ from local-action conventions by a single constant. Calibrating against the leading physical κ10² N/(STU) (unit chiral state, common scattering phase stripped) fixes that constant without using p8 or any modular result. For the real dilaton the independently calibrated source is 1/√2 of the selected normalized complex scalar; the even NSNS projection has the same ratio. A wrong leading helicity projection, mixing only one arbitrary scalar component or omitting a required pole would not necessarily pass this calibration.

## 3. Sign and slope conversion

The authors' [MZV matrix page](https://wwwth.mpp.mpg.de/members/stieberg/mzv/) defines every matrix entry using s_ij=α'(ki+kj)^2; odd weight M3 is cubic homogeneous in these variables. The four-open Γ expansion Γ(1+s)Γ(1+t)/Γ(1+s+t)=1−ζ2 st+ζ3 st(s+t)+... checks that odd-weight signs flip if the Mandelstams sign changes. Stieberger's (2.49) uses s=2p1·p2=positive squared momentum in mostly-plus, and (3.38) gives hat s1=2s. Thus in that dimensionless α'_closed=2 chart the matrix variables are **−2 times our det variables**. M3 must be multiplied by −8, not +8. The sine products use two factors of the mixed Mandelstams and are even under the common sign reversal. After the same state normalizations as M0,

    M3_normalized = 8 N,
    M3_normalized/M0_normalized = STU.

Restoring the dimensionful string slope multiplies this relative term by (α'/2)^3: the source's mixed s,t,u are −(α'/2)(S,T,U) in physical Mandelstams, while increasing the matrix input from α'=2 to a general α' scales its homogeneous cubic coefficient by (α'/2)^3. Thus the independently tree-calibrated ratio of the weight-three p8 correction to leading pole amplitude is

    A_p8 / A_p2 = + ζ(3) (α'/2)^3 STU,

for dimensional string-frame momentum invariants, with both terms in one consistent chiral state convention. Equivalently A_p8 = κ10² ζ(3)(α'/2)^3 N in the canonical unit-state and kinetic conventions of TREE-BENCHMARK, up to the common scattering phase. If expressing in Einstein momentum invariants at fixed τ background, replace α' in the dimensionless contraction by α' sqrt(τ2), rather than silently keeping string-frame momenta. The relative sign is fixed by primary matrix convention, not by modular agreement.

The p8 weight-three term is local on this slice, and the lower-degree pole subtraction cannot create an alternative local p8 polynomial with arbitrary coefficient if using this specified full disk amplitude and standard physical field normalization. This is a **tree** source calibration, not the ordinary genus-two Euler −1 mixed coefficient. The six-chiral loop measure and mixed broken-supercurrent source transport remain required. Reproduce additional exact fixtures, sign and NSNS projections using python -B check_tree_disk_audit.py. No specialist validation.

### Independent α′ magnitude calibration from the full weight-two cancellation

The primary matrix-data first row P2 (6ptP2P6 lines 0–2, linked above) also provides a stringent check, not merely the sign issue. The actual dimensional conversion multiplies the raw det P2 by +4 (even homogeneous degree two). The two sine products contribute relative weight-two corrections −(5/4)ζ2 S² and −ζ2(S²/4+T²), respectively. Therefore with a,b the two raw YM partials and a2,b2 the raw P2 partials, the complete ζ2 p6 numerator is

    S/2 { S[4 a2−(5/4) S² a] − T[4 b2−(S²/4+T²) b] }.

On the first exact collinear fixture the primary P2 partials are 1008/25 and −35; on the independent second they are −248/63 and 392/9. **Both give exactly zero** after the sine contributions, as required by the local LG/pole argument of TREE-BENCHMARK. A missing factor of four on P2 cannot pass this test, so the magnitude of the factor eight on M3 is not an arbitrary slope choice. Its odd sign is fixed separately by the primary Mandelstam definition. The leading plus projection in both YM and M3 was checked independently in the audit code. The checks of P2, M3 and M0 together calibrate the ordinary *tree* source through p8 on the projected slice.
