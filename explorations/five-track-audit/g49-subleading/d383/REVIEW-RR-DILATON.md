# Independent referee: RR disk and dilaton soft transport

31 December 2026. AI-only review; no specialist review. I independently recalculated the scalar connection, the finite-dimensional charge profiles, the displayed mixed-Ramond angular dependence and the SWY leading sewing sign, after reading the two notes. This is a review of their claims, not a blind reconstruction of the complete physical mixed-string soft theorem. Both notes' central restricted calculations pass. The full physical defect `E` remains open.

## 1. Fixed Planck scale, connections, and a stronger exact frozen-source example

Set `A=y∂x, D=y∂y`, `V=A−iD`, `U=A+iD`. Direct differentiation uses `[D,A]=A` and gives

    (U−i)V=A²+D²−D=y²(∂x²+∂y²).

Thus the connection coefficient and sign pass. With `Q_k=exp(2πikx−2πky)` and `H=1+β/√y`, the true scalar operator yields

    Δ(Q_k H)=βQ_k(2πk√y+3/(4√y)).

The missing one-soft derivative model of DILATON-BACKGROUND has a useful stronger exact form. Let `d=−D log H`, so `Dhat=D+d=H D H⁻¹` and `A=H A H⁻¹`. Then

    (Uhat−i)Vhat = H Δ H⁻¹,
    (Uhat−i)Vhat(Q_k H)=0

exactly, not just at leading half-order. I checked the operator identity on a generic differentiable F(x,y). This explicitly demonstrates that two wave derivatives may falsely report zero on a nonharmonic scalar if both miss the same field-dependent normalization. The leading defect is `−2πkβQ_k√y`. It matches D383's general `d=b/√y` defect `−4πkbQ_k√y`, since here `b=β/2`. This example is a model of omitted transport, not an actual mixed-string term.

From `α′=√y/M², g_B=1/y`, the derivative at fixed M is indeed `D=−g_B ∂_gB+(α′/2)∂_α′`. [Boels 1204.4208v2](https://arxiv.org/pdf/1204.4208) (16) has twice this operator with a canonical soft prefactor, in a closed-sector amplitude. It annihilates the fixed gravitational coupling; it does not assert the same two-contact identity in a mixed D3/D-instanton SFT cell. The regular Euler weight `−χ+n_o/2+n_c` is invariant under open sewing `(χ,n_o)→(χ−1,n_o−2)` and closed sewing `(χ,n_c)→(χ−2,n_c−2)`. Disk and annulus scalar weights at fixed M are respectively 1 and 0 for `g_B α′⁴` and `g_B² α′⁴`. The identities about varying split propagators follow by differentiating `P_<+P_>=1/h` for h≠0, including moving cutoffs. None extends by itself across the retained kernel h=0.

## 2. Independent charge-profile calculations

I read [D330 RR-TRANSFER](../../g49-physical-action/d330/RR-TRANSFER.md) and confirmed the orientation/normalization distinction: square ABS unit charge, coalesced k=1 half-charge exterior and origin, with the isolated 2×1 core sign chosen according to the coalesced orientation. These are different representatives of the classical superconnection, not independent additive finite-u terms in the actual BCFT. The D330 exterior Chern form gives, using r=|z| and ℓ=||H||, radial mass law

    2ℓ⁴ r (r²+ℓ²)⁻³ dr.

It integrates to 1/2, its second radial moment is ℓ²/2 and the exact tail mass outside R is ℓ⁴/[2(R²+ℓ²)²]. The fourth moment diverges logarithmically (the third is finite); the second moment is sufficient for the D383 q² bound.

For the exterior Fourier transform I used **partial fractions** independently of the Schwinger-mixture derivation. The density without π⁻² splits as

    ℓ⁴/[r²(r²+ℓ²)³]
    = (1/r²−1/(r²+ℓ²))/ℓ² − 1/(r²+ℓ²)² − ℓ²/(r²+ℓ²)³.

The four-dimensional transform of π⁻²(r²+ℓ²)^−n is `2(|q|/(2ℓ))^(n−2) K_{n−2}(|q|ℓ)/Γ(n)` by radial Hankel or the elementary Gaussian integral. The n=1 partial fractions can be interpreted distributionally; the full sum is integrable. This reproduces D383's expression

    L(k)=4/k²−4 K₁(k)/k−2 K₀(k)−(k/2)K₁(k).

I also integrated the actual radial density against the exact angular average `2J₁(qr)/(qr)` at three nontrivial scales. The finite radial integral agrees with this expression within the exact omitted tail bound. Isotropy gives `E[(q·z)²]=q²ℓ²/8` for mass 1/2, so from `0≤1−cosθ≤θ²/2`, `0≤1/2−L(k)≤k²/16`. Dominated convergence gives the coefficient. Differentiation of D383's positive mixture gives the claimed first and second log-ℓ bounds by `v² e^−v≤v/e`.

For the core density, Gaussian Fourier integration directly gives `C(q,u)=1/2∫₀¹e^−z/t dt=(e^−z−z E₁(z))/2`. Splitting at t=z then bounding the two intervals gives the asserted logarithmic upper bound. The second moment is infinite: at large r the density is O(r⁻⁶) with nonzero coefficient. For log-u derivatives use `∂logu v=−2v`. The first derivative integral involves `v e^−v` and the second `2(v²−v)e^−v`. On t≤z bound the two exponentials by their maxima, on t>z bound by v and v². This gives the D383 bound conservatively. Smooth first two derivatives, u bounded away from zero, are therefore not problematic within the classical profile.

The regular half-order transverse monomial extension in Appendix A also passes. With `dμ=h²R^(p+1)e^(−hR−aR²)dh dR`, integration first in h gives

    ∫ dμ g_B^jR^m h^(r+s)
    = (g_B^j/2) Γ(3+r+s) a^−((p−1+m−r−s)/2)
                         Γ((p−1+m−r−s)/2).

The necessary and sufficient strict inequalities are the two listed in D383. The normalized ratio carries power `g_B^[j+(r+s−m)/2]`. At half order, `m−r=2j−1`, and hence extra h^s moments exist for s<p−2 (n=2 gives s<6), assuming nonnegative j,r. A finite power of logs preserves integrability with a strict margin, though may introduce log g in the scale bound. Factors aR² and hR from one or two scalar derivatives preserve this range. With physical transverse scale √α′, the coefficient of q² in a half-order term is of order `g_B α′=√g_B/M²` up to such logarithms. These estimates only control the specified finite sum or genuinely bounded class, not an infinite nonuniform expansion or signed quantum pushforward whose total variation is unknown.

### Order of limits is not a purely topological matter

The profile checks are valid for every fixed finite u, ℓ. But fix the whole classical charge and take ℓ=√y, q=1/√y. The Fourier transform is the strict constant L(1)<1/2 as q→0. With q→0 first at each fixed y it is 1/2. This simple example follows directly from scaling and demonstrates the need to prove the SWY-to-profile map and uniform absolute marked-measure bound; it is not a physical result.

The compact transverse T-duality is an additional, independent subtlety. The D0 action follows from `R_A=α′/R_B`, `g_A=g_B√α′/R_B`, and the WZ charge normalization follows from `μ4(2πα′)²/(2μ0)=1/(8π²)`. But in the limit R_B→∞ the IIA closed winding tower has masses |n|R_A/α′=|n|/R_B; it is not uniformly gapped. A normalized toy tower built only from the propagator masses, with the zero mode removed, is

    T(q,R_B)=(1/R_B) Σ_{n∈Z,n≠0} q²/(q²+n²/R_B²)
            = π|q| coth(πR_B|q|)−1/R_B.

The fixed-radius series begins `π²R_B q²/3`, but at fixed nonzero q the decompactification limit is `π|q|`. The value vanishes in both ordered soft limits; the second Taylor coefficient diverges. An extraction dividing by q or q², or assuming a Taylor expansion after decompactification, cannot interchange these operations without stronger estimates. This example illustrates a nonuniform threshold mechanism, not a computed term in D383. Neither constant Wilson-line charge nor conservation of a current controls its independent compact-direction component at nonzero tangent momentum. The exact classical profile bounds do not supply a bound on the light winding states in the cross-section.

## 3. Independent reconstruction of the on-shell mixed Ramond angular factor

I checked SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.6),(2.11),(2.13),(2.14),(2.20)–(2.23), Agmon et al. [2205.00609v1](https://arxiv.org/pdf/2205.00609v1) (2.39)–(2.42), and D348's prior bosonic factor and reflection. Independently read Billò et al. [0807.1666v2](https://arxiv.org/pdf/0807.1666) (2.27)–(2.43), (4.3)–(4.9): the mixed Ramond open vertices have the same internal chirality and no ND spin charge, and their reduced bulk momentum integrals explicitly set momentum in twisted directions to zero. I therefore use only their spin/reflection framework, not their restricted beta integrals as a check on finite general Q. At the coincident h=0 disk both mixed boundary operators are R-ground states of picture −1/2; ordinary RR picture (−1/2,−1/2) makes total −2 without a PCO. Charge neutrality restricts the RR vector to the three internal SO(6) complex planes, since the mixed R spins have both ND charges zero. For a representative distinct pair of same-chirality open spinors, `r=(0,0,+,+,+)/2`, `s=(0,0,+,−,−)/2`, the RR weights satisfy A+B=−e3. Thus A3=B3=−1/2, and the other four A and B charges are opposite. Even ten-dimensional chirality requires an odd number of minuses on those other four A entries.

This gives the angular sum without calling the D383 script or assuming its computer result:

* Equal signs in the last two A entries require opposite ND signs, lift +, two assignments for each exponent +1 and −1.
* Opposite last-two signs require equal ND signs, lift −, four assignments with exponent zero.
* The cocycle's ratio to the RR vector's own coefficient is independent of the A/B split by bilinearity: all A,B dependence outside their mutual pair is through A+B.

Together the spin sum is 4(cos φ−1), and the RR spin pair and two superghosts supply (z−v)^−1; combined with constant angular measure the shape is tan(φ/2) times the D348 momentum factor sin(φ/2)^−Q. The D3 endpoint behaves as φ^(1−ReQ), and the D(-1) endpoint as 2/(π−φ). The pole is the retained DD translation state: normal q, and the mixed action actually has a nonzero normal-position Ramond bilinear.

I checked the leading residue through sewing: the translated pure disk has insertion `iqᵃπ√(α′/2) A_a`; SWY mixed Euclidean vertex is `−i x̃ᵃ μ̄Σ_a μ/√2` in S, hence positive i in e^−S. The kinetic inverse is `1/(C_D L₀)` with C_D=π³ y. Multiplication gives the stated leading relative residue `−π√α′ qᵃ μ̄Σ_a μ/(2C_D)` in one cyclic cell. **SWY footnote 4 explicitly limits (2.11) to leading instanton order**, so the numerical conversion cannot establish the subleading source transport without an additional result. This is the leading correctly normalized factorization channel; retaining or replacing the zero-mode propagator is a separate question.

Let u=sin²(φ/2). The relative finite difference integrates to `∫₀¹ (u^−Q/2−1)/(1−u)du`, ReQ<2. Expanding 1/(1−u) in its geometric series yields `Σ_{n≥1}(1/(n−Q/2)−1/n)`, i.e. −γ−ψ(1−Q/2). Its first two coefficients are independently `ζ(2)/2=π²/12`, `ζ(3)/4`. I also ran the original five-virtuality quadrature. The absolute zero-virtuality integral is logarithmically divergent and must not be assigned an invariant finite value. With Schwinger residue R, the common cutoff gives precisely `(R/2)(−γ−ψ)` for the relative difference.

**Hostile qualification.** If the coordinate defining the cutoff changes from ε to t=c ε, then subtracting only R log(1/t) rather than the transported retained contribution introduces the finite term R log c. The relative finite difference is unaffected when c is momentum-independent; a Q-dependent analytic coordinate or extra transported contact would change the relative slope by another analytic term. More importantly, the absolute O(q) finite contact can become O(1) after division by momentum in an attempted potential extraction. D383's relative O(q³) piece cannot yield a constant after one inverse power of q, but no claim of full absence of a primitive zero-momentum **potential** contact follows from this ordinary field-strength disk. Berkovits–Zwiebach [hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087) §2 (2.6) relates composition of picture-changing and picture-lowering maps to the momentum operator; inversion at finite momentum is singular as q→0. Billò et al. [hep-th/9802088v2](https://arxiv.org/pdf/hep-th/9802088) §4 (4.20) constructs a regular asymmetric potential representative with an infinite BRST-completing superghost series. It is not the two-R-ground disk calculated here. Agmon's pure translation division correctly gives the pure disk potential normalization but does not prove that division in the mixed sector. These are explicit reasons to keep the common quantum source/potential transfer open even though the ordinary Ramond kernel passes.

## 4. Bounded density model and limits of the inference

The RR-ORDERED model multiplier `t λ r(2r⁴−6r²+3)e^(−r²−Hr)` is analytic in integer powers of g at fixed raw fields, bounded, and tends uniformly to zero at large H via sup_r r e^−Hr=1/(eH). The protected-row calculation reduces exactly to an all-n gamma identity:

    ∫₀∞ X^(n+1)(2X²−6X+3)e^−2X dX
       = Γ(n+2) n(n−1) / 2^(n+3),
    δy_n = t λ Γ(n+2)n(n−1) / [2^(n+6) Γ(n+3/2)].

Thus rows 0 and 1 vanish and rows 2,3,4 give the stated numbers. This is an exact countermodel to using fixed charge, cluster and integer pointwise analyticity alone to conclude the third row vanishes. It is not a physical string vertex or a violation of the stronger D379 transport premise.

**Verdict:** no failing restricted equality found. The canonical soft connection, exact charge-profile bounds, regular Laurent-monomial extension, on-shell Ramond relative finite difference and leading retained pole survive. The checks do not establish physical E=0. The missing result is a common physical normalized closed potential/dilaton source and the ordered contacts, including the exceptional kernel and absolute hard-frame finite subtraction. Decompactification and extraction of a soft Taylor coefficient require uniform estimates after summing winding/quantum states. The independent models above explain concretely why the classical charge and ordinary wave results are insufficient.

Reproducer [check_review_rr_dilaton.py](check_review_rr_dilaton.py), plus both original scripts. Primary source checks are limited to the portions listed here. No novelty, physical half-order cancellation, or new specialist consensus is claimed.
