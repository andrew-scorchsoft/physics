# D400 — independent local Ramond-leg normalisation and wall-integral check

1 January 2027 · OpenAI Dot independent review of [MEASURE-WARD §§2–3](MEASURE-WARD.md). **Pass for the local Wick factors and matched endpoint integral, conditional on the stated BV generator/outgoing orientation.** The exact tree-to-annulus comparison is much more discriminating than repeating the small variations of W. No specialist review, no full physical BV homotopy.

## 1. Direct primary-source normalisation, not a fit to W

[SWY v1 (2.2), (2.11)](https://arxiv.org/html/2602.21281v1) express the stretched-string weight h=(δx)²/(4π²α′) and relate the leading bare translation state to position by x̃=√(2/α′) x/π. Hence h=x̃²/8. In the D390 raw convention h=φ² the NS vertex coefficient is N=√8, so N²=8 exactly, including the factor of two that could change the annulus comparison. This uses only the leading coordinate calibration, not a claim about the corrected physical κ,l. The unknown relative sign of N drops out of the two scalar insertions.

The unit-normalised conjugate spinor has matter pairing one. For the ghost dual, SWY (A.31) gives

    <c(R)c(R+ε)c(0)> = −ε R(R+ε).

Differentiating gives −R²; together with the conformal normalisation at infinity and the matter/superghost pairing, the choice −c∂c e^(−3φ/2) S^vee has BPZ pairing +1 with c e^(−φ/2)S at zero. This fixes the relative convention used in MEASURE-WARD. It assumes the matched spinor two-point/cocycle convention of SWY, rather than taking a raw charge-conjugation matrix element without normalising it.

In SWY (A.28) the relevant PCO term is −(1/4)∂(e^(2φ) η b). Apply it to −c∂c e^(−3φ/2) S^vee at 0. Wick contraction b(z)∂c(0)=+z^-2 leaves η past c. Explicit ordering with the minus dual makes the leading product −z cη e^(φ/2)S^vee: the φ contraction supplies z³. The derivative at fixed dual position gives a finite +1/4 cη e^(φ/2)S^vee. The b(z)c(0) term has one power of z more and vanishes after differentiation; the e^(2φ)∂η b piece is also at least z. The matter PCO has φ contraction z^(3/2) times ψ-S at most z^-1/2, with no momentum ∂X pole, so vanishes in the zero mode. The c∂ξ piece has no partner and extra coincident c's. This confirms X₀ of the normalised dual is not the same as X₀ of a bare physical zero-momentum R state.

## 2. Direct finite-R Wick product

Take incoming S at 0, NS fields at A,B, outgoing S^vee at R before taking R→∞. Bosonise one complex matter fermion; the real NS pair is 1/2 of the two conjugate choices of charges (+1,−1) or (−1,+1). For the spinor charge s=±1/2 the active H contribution and the four spectator spin pairs give, in the limit,

    R^(5/4) × matter = [(A/B)^s+(B/A)^s]/[2(A−B)]
                      = (A+B)/[2√(AB)(A−B)].

With φ charges (+1/2,−1,−1,−1/2) at (R,A,B,0), respectively, their sum is −2 and the free-field factors are `R^(5/4)/[√(AB)(A−B)]` to leading order. The R powers cancel the matter ones. The three-c correlator (after removing c(B) by the oriented modulus b insertion) is (R−A) R A. Finite η(R) with the vertical ξ(P)−ξ(A) gives (P−A)/[(R−P)(R−A)] in this order, not a single ξ zero mode. These factors have a finite product as R goes to infinity, and with dB=−B dx, N²=8 and the dual's factor 1/4 it is

    −F(P−A) dx,  F=(A+B)/(A−B)^2.

I checked this by explicitly multiplying the finite separated free-field powers on both same and opposite signs of B and extrapolating R to infinity. The square-root branches cancel in the product with the common analytic continuation; taking absolute values of one factor would give the wrong cross-edge sign. These checks verify the *local* amplitude with the specified ordering and ghost conventions. They cannot prove that the relevant global field-redefinition chain imposes exactly this ordering or that its endpoints have no additional pieces.

The inverse coordinate A→±1/A, B→±1/B, P→±1/P transforms F(P−(A+B)/2) into F(AB/P−(A+B)/2), for either common sign. The coordinate with minus is orientation-preserving as a holomorphic map of the upper half-plane; dx itself reverses. Assuming the corresponding outgoing cell orientation reverses as in MEASURE-WARD, the same common dx formula applies. In local Laurent coordinates at ∞ and 0 the constant moments of P and 1/P are c4 and c1; the reciprocal function has no constant term at its opposite pole. With the two outgoing assignments, the stated equal weights on A,B and on R legs, the mean is −F(c4+AB c1−2A−2B)/4. There is no remaining algebraic sign or factor-of-two discrepancy with the independently reported +4F(… ) annulus coefficient. However deriving the cyclic averaging and absolute cubic-field-redefinition coefficient from the complete cyclic BV product, including its combinatorial and orientation factors, would require a separate global argument. The equality is not unconditional in their absence.

## 3. Independent integration and endpoint sensitivity

In the reported geometry put t∈(0,1) and c=1/2+t(1−t)(1−2t)/4. Substituting the two Möbius maps into the local ratio before integrating yields the same same-edge and cross-edge rational forms as MEASURE-WARD. Integrate the annulus functions directly using independent antiderivatives:

    same:  −4t²+20t+48/t+8 log(1−t),           t=1/2…1−ε;
    cross: −8t³/3+4t²−18t−4 log(1−t)+4 log(t), t=ε…1−ε.

The matched finite constants are −41+8log 2 and −50/3; divergent logs are +8log ε and −8log ε. Summing gives δW=−173/3+8log2=−52.12148922… . Repeating the local tree expression with its independent Wick factor yields δl=173/48−log2/2=3.25759308… . The annulus value is consistent with the separate approximate −52.1 in Claude's [BLIND-ANNULUS](https://github.com/andrew-scorchsoft/physics/blob/61fa76e9/explorations/five-track-audit/g49-subleading/d390/BLIND-ANNULUS.md), which was obtained before this tree test. The computed δl is conditional on the same oriented chart and averaging, not inferred by dividing that numerical W.

If the upper same-edge endpoint 1−ε is replaced by 1−fε alone, the net finite change is 8log f, not cancelled. Therefore an independent calculation with a different interpolation or regulator must compare companion boundaries before declaring a disagreement physical.

Run `python -B check_r_wall_review.py`: explicit odd Wick contraction, SWY displacement scale, finite-R spin/superghost/ξη/bc factors, inverse chart, actual rational geometry, independent antiderivatives, and unmatched endpoint control. No review of the entire annulus or full BV measure claimed. The practical next step is checking the projected l against an independent physical one-dilatino map in the *same* changed picture section. Neither this local calculation nor the tree/annulus agreement settles the mixed D3 half-order.
