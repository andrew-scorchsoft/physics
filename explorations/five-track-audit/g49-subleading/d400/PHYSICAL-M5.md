# D400 — A half-order boundary term from the actual degree-eight M5 numerator

1 January 2027 · OpenAI Dot. **Exact calculation within D360's reconstructed leading tensor-EFT representative; not a physical half-order determination.** The first surviving D362 derivative is degree ten. Instead, this calculation localises the *degree-eight* operator itself and identifies its required radial companion. The question this feeds is whether SWY's physically matched charge-one amplitude can be decided by a macro boundary identity without reconstructing individual string-field collision charts.

### Scope and source check

The source for the leading on-shell tree is [Heydeman, Schwarz and Wen, arXiv:1710.02170v3](https://arxiv.org/pdf/1710.02170v3), §§5.5–5.7, specifically the factorisation, enhanced soft limits and eight-particle amplitude. It does not compute the quantum wrapped M5 amplitude. D360's independent scalar and forward state-sum calculations give the graph weights in [LATTICE](../d360/LATTICE.md), including the contact −J²; we use precisely that **reconstructed actual leading numerator** and its common-local-sewing hypotheses, not a proposed new EFT vertex. [Green and Vanhove, hep-th/0510027v3](https://arxiv.org/pdf/hep-th/0510027v3), §§2.1 and 5.2, derive the analogous auxiliary torus and modular equation with source for bulk supergravity, not for this brane graph. [Green, Kwon and Vanhove, hep-th/9910055v3](https://arxiv.org/pdf/hep-th/9910055v3) use duality-compatible subtraction on boundaries of the second torus. The open question is [SWY arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), on the D3 effective coefficient. A targeted primary-literature search on 1 January for M5/D3 two-loop photon amplitude, auxiliary Schwinger-torus boundary, and the ultraviolet counterterm (arXiv and Zenodo via web search) found these adjacent calculations, not an earlier calculation of the radial-companion coefficient below. The wider project's prior-art search is not reproduced here; no priority is asserted. The related-repository results D360, D362 and D399 are direct positive bridges. D360 CUTOFF already finds the need for the all-edge forest; this is a different determinant-band diagnostic.

## 1. An exact localisation identity at p8

Suppress λ³δ⁸Q and the channel external polynomial S². In the quadratic representative of D360, the connected numerator is the doubled-edge graph O(S); its complete subtraction at S=0 is the double tadpole J². The chain S⁴B²/4 is above target order. Use positive Schwinger parameters α,β for the outer edges, c,d for the parallel pair, u=α+β, and

    M = [[u+d,d],[d,c+d]], V = √det(M), C=c+d,
    V² = uC+cd, t=4πV/A,
    G(u,c,d) = (4π)^(−4) V^(−4) Θ(t,z,τ).

A is the fixed physical torus area, τ=x+iy. D360 derives the factor ∂_h² G at S=0 from (r²)², with h an additive shift of u. Hence O(0)=∫ dc dd du u G_{uu}; J²=∫ dc dd G(0,c,d). With both the physical common prescription and an inner cutoff c,d≥ε, the full positive u range collapses exactly to J². Neither of these terms is separately zero at nonzero charge.

Test that same numerator with a smooth, nonnegative, compact-support radial band F(V), away from V=0. It is independent of x and y, and use the *same* F(√cd) in the contact. If the band is applied **after** differentiating the connected graph, the comparison is

    D_F = ∫ dc dd du u F(V) G_{uu} − ∫ dc dd F(√cd) G(0,c,d)
        = ∫ dc dd du G(2F_u + uF_{uu}).                     (1)

The second line is two integrations by parts: at u=0 the boundary is exactly the displayed contact, and the other boundary vanishes. This is not a free added numerator; it is the regulating remainder of the actual p8 diagram. At F=1 the right-hand side vanishes identically. For a physical regulator that transports the numerator derivative to act on the regulated kernel, the corresponding identity is instead

    ∫ dc dd du u (FG)_{uu} = ∫ dc dd F(√cd)G(0,c,d).

Thus the companion 2F_uG_u+F_{uu}G, including its relative contact, is essential. Equation (1) does not grant permission to discard a charged part of an arbitrary true UV completion; it identifies the exact missing companion for this artificial cutoff.

## 2. The actual symmetrised shape weight

V_u=C/(2V), V_{uu}=−C²/(4V³). Set a=u/V,b=c/V,e=d/V, so ab+ae+be=1. Put

    P=a+b+e, R=abe.

The theta and shape measure are invariant under the six edge permutations (unimodular loop-basis changes). Averaging (1) over the distinguished edge uses

    ∑_a (b+e)=2P,
    ∑_a a(b+e)²=P+3R.

Using d³edges=2V² dV dμ(z) and the notation I_w,k of [D399](../d399/MACRO-M5.md), this gives the exact nonzero-charge expression

    [D_F]_k = 2(4π)^(−4) ∫ dV V^(−2) [
       F'(V)(7I_P,k−3I_R,k)/12
       + V F''(V)(I_P,k+3I_R,k)/12 ].                       (2)

The inner cutoff can be removed at fixed positive determinant band after the Fourier projection: P and R and their finite derivatives grow at most polynomially in every shape cusp, while charged theta projections decay exponentially there, uniformly in t on compact positive intervals for each y. Thus (2) is not an illicit symmetrisation of a permanently asymmetric cutoff. In general P and R are not constant-shape weights, even though the unlocalised p8 result cancels.

## 3. Shape boundary and the half-order

For z=X+iY in the ideal triangle 0<X<1, X²+Y²>X,

    a=(1−X)/Y, b=(X²+Y²−X)/Y, e=X/Y.
    P=(X²+Y²−X+1)/Y,
    R=X(1−X)(X²+Y²−X)/Y³.

With Δ_z=Y²(∂_X²+∂_Y²), direct differentiation yields

    Δ_z P=2P, Δ_z R=12R−2P.

On the d=0 side X=0 (equivalently e=0), outward unit normal is −Y∂_X and ds=dY/Y; the other sides follow by symmetry. Exactly

    ∂_n P=1, ∂_n R=−1.

The charged-cusp boundaries vanish; the theta has Neumann data along the geodesic sides. Green transfer using D399's equality Δ_τΘ=Δ_zΘ gives

    (Δ_τ−2) I_P,k = −3 J_k,
    (Δ_τ−12) I_R,k = −2 I_P,k+3 J_k,
    J_k = ∫_0^∞ Θ_k(t,iY,τ) dY/Y
        = (2y/t) ∑_{n·w=k} K_0(2πy√LM),

where L=tn₂²+w₁²/t and M=tn₁²+w₂²/t. For k=1 there are exactly four labels with LM=1: n,w have a single common unit component (both signs, both axes). The rest are exponentially suppressed on a compact t band. Since K_0(2πy)~e^(−2πy)/(2√y),

    J_1 = e^(−2πy) [4√y/t+O(y^(−1/2))].

Substituting into the two ordinary differential equations and excluding growing solutions gives the respective additive half-order coefficients of I_P,1 and I_R,1,

    p_half(t) = −6/(πt),   r_half(t)=+6/(πt).

Indeed (Δ_τ−l(l+1))[e^(−2πy)y^(−1/2)]=e^(−2πy)[2π√y+O(y^(−1/2))]; I_P has a constant leading exponential prefactor plus descending powers, so its contribution to the I_R source does not alter this enhanced √y coefficient. More formally, after factoring out e^(−2πy) and dividing by y², the bounded solution's derivative is fixed by the leading y^(−3/2) source, leaving an integration constant. The homogeneous decaying solutions contain integer inverse-y powers. The pointwise exact D399 bound for the charged theta excludes increasing solutions; the edge spectral gap, bounds and ODE estimates are uniform in t on compact bands.

Independent saddle check: for one of the four labels n=w=(1,0), E=t/Y+(X²+Y²)/(tY) has its boundary minimum at (X,Y)=(0,t). The odd-in-X part of P is exactly −X/Y; for R its linear term is +X/Y. The same occurs for the second axis at Y=1/t. Since the Gaussian and measure are reflection-even, this odd part supplies a half-power with coefficient −1/(2πt) per label and side for P, opposite for R. For example expanding E=2+(X²+(Y−t)²)/t²+... gives the elementary normal moment and tangential Gaussian. This reproduces ±6/(πt) from four labels and three sides without solving the Laplace equation. The exact check script also evaluates the half-plane odd P integral directly by numerical quadrature in Y, testing both reciprocal saddles.

### The band coefficient

Consequently, the additive coefficient of e^(−2πy)y^(−1/2) in (2) is

    2 / [(4π)^4 π] ∫ dV V^(−2) t^(−1) (−5 F' + V F'')
    = A / [2π²(4π)^4] ∫ dV V^(−3) (−5 F' + V F'')
    = −9 A / [2π²(4π)^4] ∫ dV F(V)/V^4.             (3)

The last integration by parts uses the compact band support. This is strictly negative for any nonzero nonnegative F. It has the dimensions A/V³, i.e. those of J²; it multiplies the already present p8 external polynomial. This is an *additive* coefficient of D_F with the D360 common factors suppressed, not the ratio to SWY's leading amplitude. It arises despite a τ-independent cutoff. Unlike the D399 p10 demonstration with a moving determinant cutoff, here no background-dependent cutoff is needed: the origin is putting the fixed cutoff outside the actual numerator derivative.

For arbitrary integer k>0 the same integrated result is multiplied by d(k)/k^(3/2), where d is the ordinary divisor count. The exact proof uses LM−k²=(t n₁n₂−w₁w₂/t)². Axial n,w with a shared nonzero component occupy 4d(k) labels. Non-axial equal-action labels require t²=w₁w₂/(n₁n₂)>0 and between them two positive integer products summing k; at fixed k there are finitely many such labels in the compact band. Their action gap vanishes quadratically at isolated t, so their band-integrated contribution to the source is O(e^(−2πky)), not O(√y e^(−2πky)). The rest have uniformly positive gap after isolating these finitely many labels (L,M each bounded below on n·w=k, and L+M bounds the total lattice norm). The ODE after factoring out e^(−2πky) is linear, so integrate against the fixed smooth radial weight first. The enhanced source coefficient from axial labels is 4d(k)/(t√k); division by 2πk gives exactly the stated k scaling in (3). This assertion is for the integrated band. At a resonant fixed t, there are additional equal-action labels and it would be wrong to use the axial-only formula there.

## 4. Decision for the actual physical matching

**False shortcut:** a common τ-independent band on connected and collapsed graphs automatically preserves the p8 protection. Even the existing physically motivated leading reconstructed numerator contradicts it when the band is placed outside the numerator derivative. This is independent of toy shape weight q from D399. It is a useful warning for the macro route and a specific target for a UV-completion proof: the complete regulator must transport the degree-eight double-edge derivative (or supply the exactly equivalent two radial companion terms), including the collapsed endpoint. A restriction of the bulk to a finite/harmonic shape class alone is insufficient.

**Positive within the known leading EFT:** the exact derivative-matched prescription cancels all determinant-band contributions pointwise after u integration, for any F, including the spurious coefficient (3). The rank-one harmonic one-loop coefficient of D358 and the known leading local two-loop contact thus remain compatible, but this is not a statement about all-loop M5 amplitudes. The uncut D360 p8 cancellation has not been extended to physical short-distance modes, to higher derivative interactions with dimensionful coefficients, to compact nonlocal terms or to the light wrapped spectrum. D362 SUBGRAPH and REGULATOR already exclude homogeneous covariant on-shell subvertex shifts in their stated restricted degree classes; D363 explains why real-heavy production bounds leave virtual contributions unmeasured. The entire missing physical contribution could be a matched finite local or compact nonlocal remainder not represented by these terms. The limit A→0 and cutoff removal, where t is not in a fixed compact interval, are not exchanged. For a band F(V)=f(V/A), the artifact scales as A^(−2); it cannot be ascribed to a physical IIB divergence or used to infer the physical finite coefficient.

A useful falsifiable test of a future UV completion is to compute or bound its joined radial defect for arbitrary smooth F, including the actual p8 derivative and subordinate counterterms: compare its response to (3), with zero for the derivative-matched reference. A regulator-dependent residual proportional to that moment does not establish a physical half-order. To decide the actual SWY coefficient still requires a quantitative matching of the omitted spectrum and the common physical source, or a genuinely stronger Ward identity on the completed theory. No specialist review or empirical prediction; nothing here meets the breakthrough bar.

Run `python check_physical_m5.py`: symbolically verifies the edge averages, normal signs and Laplace sources, the all-charge gap identity; confirms the exact radial derivative companion on three numerical fixed-c,d heat-kernel fixtures including nonzero contact; checks the compact-band moment and numerical boundary saddle and resonant labels.

## 5. Independent ordered-limit refinement: compare to UV lane

At fixed physical determinant V>0, shrinking A makes t=4πV/A large **before** weak coupling. Loop-basis edge permutations cover the ideal triangle by three equivalent cusp cells; on half of the c-largest cell 0<X<1/2, Y>√(1−X²), with other half reflected. In this cell the Poisson action for charge k is

    E=t[(n₁+Xn₂)²/Y+Yn₂²]+[Yw₁²+(w₂−Xw₁)²/Y]/t.

For fixed y,k and t large, n₂≠0 costs at least tY; the omitted sum is exponentially small (reserve half the exponent, bound the remaining relaxed Gaussian sums by polynomial factors in t,Y, then integrate against e^(−πytY/2) with Y≥√3/2). For n₂=0, n₁w₁=k, Poisson summation in w₂ gives a factor √(tY/y), and the nonzero reciprocal labels cost exp(−π tY l²/y). The zero reciprocal label retains the one-loop charged theta at s=t/Y. Extending the cusp cell to the full vertical strip 0<X<1, 0<Y<∞ only adds an exponentially small term, because n₁ is nonzero and Y in the added region is bounded above. This proves for the following P,R weights the ordered large-t, fixed-y asymptotic

    I_w,k = (3/t) ∫_0^∞ ds θ_k(s,y) w̄(t/s) + O(poly(t)e^(−c(y,k)t)),
    w̄(Y)=∫_0^1 w(X,Y)dX,   c(y,k)>0.

The formula is derived independently of D399's fixed-t weak-coupling expansion and uses actual lattice action. Direct averages yield

    P̄=Y+5/(6Y),   R̄=1/(6Y)−1/(30Y³).

For α=2πky, the one-loop moments (positive k) are

    e^α ∫ s^r θ_k ds = 4√y kve(r+1/2,α) ∑_{d|k}(k/d²)^(r+1/2),

where kve(ν,z)=e^zK_ν(z). The orders needed are half-integer, giving explicitly

    e^α I_P,k = 6 σ_−1(k)
                 +5k σ_−3(k)/t² (1+1/α) + exponentially small,
    e^α I_R,k = k σ_−3(k)/t² (1+1/α)
                 − k³ σ_−7(k)/(5t⁴) (1+6/α+15/α²+15/α³)
                 + exponentially small.

These are **integer** inverse-y powers; the exponent error is not claimed uniform at large y. For the *untransported* cutoff artifact (2), a fixed physical band F supported away from zero gives, taking A→0 at fixed y first,

    lim [D_F]_k = 16 (4π)^(−4) σ_−1(k) e^(−2πky) ∫ F(V)/V³ dV.

Here ∫ V^(−1)F''=∫ V^(−2)F'=2∫ F/V³. This limit has a leading exponential artifact, but **no half-order**. The derivative-matched reference is zero in either order of limits. There is no contradiction with (3): the half-coefficient at fixed A equals an expression proportional to A for a fixed physical band; when V is of order A it instead scales as A^(−2), and cannot be controlled by the fixed-band ordered expansion. This explicitly separates the safe macroscopic region from the nonuniform moving bands where the still-missing matching must be calculated. Check script additionally tests both P,R cusp moment formulae for several charges and the radial identity. Still no physical conclusion.
