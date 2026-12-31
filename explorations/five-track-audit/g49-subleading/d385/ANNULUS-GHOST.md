# D385 — actual compact mixed-annulus superghost current and free-PCO spin response

**Partial physical projected result.** In a fixed compact matched-baseline D(−1)/D3 annulus, the attached matter PCO spin sum vanishes at zero active flux (D373). Moving one matter PCO off its BCC produces an exact quadratic spin response; inserting the antighost-contracted superghost-dilaton primitive produces an exact *linear* response. The latter comes from the spin-dependent harmonic component of the superghost current on the doubled torus, not from the planar local collision poles alone. This is a calculation of a specified primitive one-form component, including the real BCC charges, prime-form ghost correlator, bc zero-mode normalization and odd-spin restriction. The ghost-only branch and completed vertical chain are distinct obligations. This does not establish a physical dilaton anomaly or the half-order coefficient.

## 1. Actual compact geometry and the new representative

Use the pure-spectator-matched annulus and conjugate BCC pairing of [D373 SPIN](../d373/SPIN.md). Denote the doubled torus τ_ws=it, and choose distinct insertion points u,v on the BCC boundary, z=u−v=iy, 0<y<t, and x=z/2. This chart uses the ordinary GSO signs δ₂=−1, δ₃=1, δ₄=−1. For the opposite spectator use the complementary segment orientation with its own matched reference, not a periodic continuation of a BCC field through its cut. The even-theta formulas below hold separately in these charts.

[Mamade, 2612.39804v1](https://arxiv.org/pdf/2612.39804v1), §4 (4.2–5), raises the NSNS ghost-dilaton primitive to (0,0):

    χ_(0,0)=−(∂c−bar∂cbar)/2 + (c∂φ−cbar bar∂φbar).

The second parenthesis is a restricted small-Hilbert-space state. Its BRST descendant removes the apparent sign difference from the bosonic representative. This is not a proof that the local representative difference integrates to zero on an arbitrary partly subtracted quantum chain. The paper specifically leaves PCO collisions, vertical integration and superghost zero-mode issues. [Fırat, 2612.39791v1](https://arxiv.org/pdf/2612.39791v1) gives a bosonic open-closed curvature result; it does not settle those superstring terms.

On an annulus with two NS BCC vertices in picture −1, after raising this closed mark to (0,0), there are two free picture changes. In the compact section of this note attach one to u, leaving the other at a=v+d away from v, excluding spurious poles and local coordinate collars. Initially take zero active flux J=0 and zero transverse displacement h=0.

The part of X_u that raises the matter state on tangent plane 1 gives its conjugate ND4 BCC pair charges

    u, attached top:     H₁=−1/2, H₂=−1/2;
    v, bottom:           H₁=−1/2, H₂=+1/2;
    a, free matter PCO:  H₁=+1,   H₂=0.

These are the actual same-plane excited-twist allocation of D373: before raising, the u bottom charges are (+1/2,−1/2), and the plane-1 supercurrent lowers H₁ by 1. At v the conjugate top excitation would raise H₁ by 1, which the free PCO supplies. The ND excited bosonic operator at u and the corresponding bulk/boundary derivative at a are the same real twist excitation channel. Their correlator is spin-structure independent; its local OPE as a tends to v gives the D373 normalized conjugate excited-twist two-point function. The ghost exp(φ(a)) exp(−φ(v)) contributes one vanishing prime factor, canceling the matter-supercurrent singularity in the picture-raising OPE. Thus the remaining common factor C(a;u,v,t) has a finite nonzero limit in any subcell with nonzero conjugate excited-twist covariance. D373 TWIST / DET-RATIO supplies that covariance and positive compact denominator. Alternatively, a sufficiently small but nonzero fixed separation z has nonzero conjugate OPE norm. We make no global approximation of the compact BCC determinant by a separated vacuum cylinder.

The second internal plane allocation has conjugate tangent charges and the same even-theta spin functions. At the attached limit the two actual bosonic covariance factors are conjugate norm weights (D373 SPIN); hence they do not cancel the leading local result below by an arbitrary relative sign. The normal-mode matter term with one attached PCO is proportional to χ and absent at h=0. A different ghost-only branch of X_u can carry η exp(φ) times the bottom state; it is not the matter component evaluated here.

## 2. Actual annulus spin and superghost determinant

The chiral spin fields and bosonized superghost formula on the annulus double are given by [Abel–Schofield, hep-th/0412206v2](https://arxiv.org/pdf/hep-th/0412206v2), (2.43–45), with the reciprocal theta and negative charge products for φ. [Abel–Goodsell, hep-th/0512072v3](https://arxiv.org/pdf/hep-th/0512072v3), (2.12–22), fixes the pure-matching OPE weights. We strip only spin-independent powers of the prime form, the bosonic excited twist/displacement correlator, common determinants and local-coordinate data, as in D373. Use θ_ν(z|τ_ws) with periods 1, τ_ws and prime form E(z)=θ₁(z)/θ₁′(0).

The three normal complex fermions are unmarked and bring θν(0)^3. The two tangent charge sums have arguments d−x and x. The attached top has φ charge 0, the v bottom −1 and the free matter PCO +1 at a. The superghost factor is E(d)/θν(d), not the vacuum factor 1/θν(0). Accordingly the actual OPE-normalized spin numerator in this component is

    S(d,x) = Σ_(ν=2,3,4) δν θν(0)^3 θν(x) θν(x−d)/θν(d).    (1)

In this matter component the residual eta-xi normalization is that of the ghost spin correlator (2.45), with no extra explicit η or ξ fields. In the odd spin structure six real normal fermion zero modes are untouched. At generic d≠0 with θ₁(d) nonzero the numerator θ₁(0)^3 is identically zero before taking a limit. It cannot supply a compensating odd-spin term on this strict subcell. The coinciding-d odd superghost zero-mode problem must instead be treated via the actual regulated sector; no general odd-spin vertical vanishing is inferred.

The bc check is independent of ν. On the doubled torus there is one periodic c translation zero mode and one b modulus zero mode. In the hard section, take the standard local position antighost at v to contract the bottom c(v), leaving the c(u) to saturate translation and the annulus modulus antighost to saturate b. For the reduced primitive c(p)∂φ(p), its extra position antighost picks ∂φ(p) and leaves exactly the same zero-mode pairing. This can be seen as the iterated residues b(v′)c(v), b(p′)c(p), then B_t c(u), with contours restricted around their own punctures and fixed annulus modulus. The zero-mode pairing is the normalized Beltrami/constant quadratic differential pairing, nonzero before the spin sum and identical across spin structures. There are no free bc fields in the selected X₁ term at a. The sign common to this primitive component depends on full orientation and does not affect the following zero/nonzero test. Other components, including X₀ with an explicit c and X₂ with b, have different contractions and must be included in a complete face. We are not replacing those with this bc pairing.

## 3. The unmarked zero is quadratic in the free PCO displacement

Define K(x)=θ₁(x)^2 θ₁′(0)^2. The standard Riemann identity used in D373 is

    R(A,B)=Σ δν θν(0)^2 θν(A) θν(B)
          =2 θ₁((A+B)/2)^2 θ₁((A−B)/2)^2.

Thus R(x,x)=0, ∂_A R(x,x)=0, ∂_A²R(x,x)=K. From (1) and evenness,

    S(0,x)=0,   ∂_d S(0,x)=0.

The heat equation 4πi ∂_τ θν(z)=∂_z² θν(z) applied to R(x,x)=0 at fixed x gives

    Σ δν θν(0) θν″(0) θν(x)^2 = −K.

Differentiating the denominator in (1) is essential. It follows that

    ∂_d² S(0,x) = K−(−K)=2K,
    S(d,x)=d² K+O(d³).                                      (2)

For generic BCC separation z, K≠0. The attached D373 zero is exact, but it is not an identity in the position of a free PCO. This statement is about the physical matter-operator component with one attached PCO, not a claim that the unrestricted unmarked on-shell annulus amplitude changes under a consistent picture section. At h=0 the difference can be a moduli-boundary or vertical contribution.

## 4. Explicit superghost current: elliptic and harmonic parts

Put F(w)=∂_w log E(w). The chiral superghost current with charge insertions +1 at a, −1 at v has exact normalized correlator in the present even-spin compact cell

    Lν(p;a,v) =
      ⟨∂φ(p) exp(φ(a)) exp(−φ(v))⟩ν /
      ⟨exp(φ(a)) exp(−φ(v))⟩ν
      = F(p−v)−F(p−a)−θν′(d)/θν(d).                         (3)

Derivation: insert an additional *integer* neutral pair exp(φ(p+ε)) exp(−φ(p)). Their OPE is E(ε)[1+ε ∂φ(p)+O(ε²)] in the local linear coordinate. Divide the four-exponential correlator by the unmarked two-exponential correlator and E(ε). The cross prime factors differentiate to the first two terms in (3). The total ghost theta argument becomes d+ε; differentiation of the reciprocal theta gives the last term. Thus no assumption of an independently free planar φ boson is allowed for its global zero-mode part. In an alternative chiral trivialization an overall spin-independent regular connection may be added; multiplied by S(d,x) it cannot change the linear coefficient found below.

Check periodicity: F(w+τ_ws)=F(w)−2πi and θν′(d+τ_ws)/θν(d+τ_ws)=θν′(d)/θν(d)−2πi. Both shifts in (3) cancel when a moves around τ_ws together with its ghost charge (the full BCC matter correlator has its own cut). The local pole residues are +1 at p=v and −1 at p=a. Omitting the harmonic term would fail the charge-position quasiperiodicity even at even spin and distinct points.

Multiply each term of (1) by (3). The primitive spin response is

    P(p;d,x) = [F(p−v)−F(p−a)] S(d,x) − T(d,x),
    T(d,x) = Σ δν θν(0)^3 θν(x) θν(x−d) θν′(d)/θν(d)^2.    (4)

At fixed bulk p away from u,v,a, the first term in P is O(d³). At d=0, T=0; but

    T′(0,x) = Σ δν θν(0) θν(x)^2 θν″(0) = −K.

Therefore

    P(p;d,x) = d K(x)+O(d²).                                (5)

The leading term is nonzero, independent of p, and one order earlier in the free-PCO displacement than the unmarked response (2). This is a **global superghost harmonic contribution**, distinct from the explicit local single/double-pole OPE of D383. It survives after multiplication by the nonzero regular attached-limit bosonic factors C; for this matter-associated component they do not generate an inverse power of d.

For the image primitive c∂φ−cbar bar∂φbar, one must pull the antiholomorphic antighost contraction back with the reflected position p* in the doubled surface. In a flat reflected chart the position one-form has the structure P(p)dp−P(p*)dp* (common orientation and normalization separately carried); the leading constant in (5) is proportional to dp−dp*, which vanishes on tangential motion at the boundary, not on a normal displacement in the bulk. We have not integrated the reflected/spin/BPZ sum over the global vertical chain.

The residue of the marked primitive at the free PCO is −S(d,x) times the common factors and at the remaining bottom is +S(d,x). The paired local residues cancel on a contour enclosing both away from other punctures. The harmonic term nevertheless contributes on paths with nonzero relative periods. Thus a check confined to paired short-distance residues is insufficient. Similarly at an even-spin spurious point d=dν where θν(dν)=0, the corresponding term of S generically has a simple pole (the other even spin structures are regular there). The corresponding T contains a double pole. For example θ₄(d) vanishes at τ_ws/2. These are actual reasons that a globally free picture section can fail, not a physical singularity in a completed amplitude.

## 5. Both matter PCOs free: useful local balanced section test

Let the PCOs carrying the same respective conjugate tangent allocations move from u,v to u+s,v+t, with both BCCs now bottom. For the same normalized tangent branch, the actual bosonization charge sums give

    S(s,t;x)=Σ δν θν(0)^3 θν(x) θν(x+s−t)/θν(s+t).

The φ charge residues occur at both original BCCs and both PCOs. Its harmonic term is −θν′(s+t)/θν(s+t). The same Riemann and heat identities imply

    S(s,t;x)=K(s²+t²)+O((|s|+|t|)³),
    P(s,t;x)=K(s+t)+O((|s|+|t|)²)

for the reduced primitive at a fixed generic marked p. The absence of a mixed st term in the hard spin numerator is exact at quadratic order. The case s=0 reproduces (1)–(5). The balanced local choice s+t=0 cancels the harmonic part exactly in each even spin structure (since θν′(0)=0); its surviving local current difference multiplies S=O(s²), hence gives O(s³) near the attached chart. This is a concrete potentially useful *local picture section*, not a construction of a global gluing-compatible section and not an odd-spin zero-mode prescription. In the full two-free matter block there are additional allocations (including a free normal-plane pair); the equations in this section concern the continuation of the same physical internal excited branch only. At the attached/h=0 limit those other allocations have absent local matter picture-raising OPEs or extra separation powers, but their finite cells and vertical partners may still matter.

## 6. Where the physical question remains

This is an actual superghost current computation on the matched compact annulus with two BCCs; the nonzero local primitive (5) is not just a general OPE argument. It identifies the spin-dependent reciprocal-theta derivative as a concrete missing term in a ghost-dilaton representative comparison. A computation of the actual marked annulus must carry that term and its reflected counterpart in the same moduli-space integration as the PCO wall and the exceptional-state seam.

There is another φ-charge-allowed branch in the one-free chart: the attached open NS X_u ghost piece (η expφ times bottom), the free X₀=c∂ξ, and the unraised v bottom. Its genuine eta-xi contraction is different from this matter determinant. Its spin numerator after stripping normalizations is Σδν θν(0)^3 θν(x)^2/θν(2x), i.e. (1) at d=2x. This branch and its vertical eta-xi primitive are addressed separately in D385; the result (5) **does not assert their absence**. Nor does it give the full difference between the two ghost-dilaton representatives, since that involves Q on primitive and other states, the modulus boundary, moving cut and actual superghost zero modes in the odd spin sector. The compact marked branch overall has the relevant relative g_B R~√g_B grade in the SWY measure; a residual term at this grade would be important only after physical source transport. No uncanceled physical residue has been found.

Numerical/symbolic reproducibility: [check_annulus_ghost.py](check_annulus_ghost.py) checks theta identities, derivative relations, current quasiperiodicity, the neutral-pair construction, local residues and actual nonzero compact fixtures using two independent theta implementations; it does not evaluate complete compact BV/vertical integrals.

## Appendix A. Exact closed form in the one-free matter chart

There is also an exact expression for (1), not merely its Taylor coefficient:

    S(d,x)= [θ₁′(0)/π] · θ₁(x)θ₁(x−d)θ₁(d)²
                         /[θ₂(d)θ₃(d)θ₄(d)].              (6)

Derive it using the genus-one Szegő kernel Kν(w)=θν(w)/(θν(0) E(w)). Its two-kernel addition identity is

    Kν(x)Kν(d−x)/Kν(d)
       = F(x)+F(d−x)−θν′(d)/θν(d).

This follows from the standard theta addition formula (equivalently compare meromorphic functions of x with poles at x=0,d; their residues and constant from x→0 fix the identity). Since Kν is odd for even ν, substituting this identity into (1) gives

    S = E(x)E(x−d)/E(d) · H(d),
    H(d)=Σ δν θν(0)^4 θν′(d)/θν(d),

because the F terms cancel by the Jacobi abstruse identity.

To evaluate H, use the Jacobi elliptic sn, cn, dn identities with elliptic argument u_e=π θ₃(0)^2 d, modulus k²=θ₂(0)^4/θ₃(0)^4, k′²=θ₄(0)^4/θ₃(0)^4. Then θ₂(d)/θ₃(d) is proportional to cn/dn and θ₄(d)/θ₃(d) to 1/dn. Consequently

    H=−θ₂(0)^4 ∂_d log(cn) + θ₃(0)^4 ∂_d log(dn)
     =π θ₃(0)^2 θ₂(0)^4 k′² sn³/(cn dn).

Convert back to theta ratios using the usual definitions of sn, cn, dn and θ₁′(0)=π θ₂(0)θ₃(0)θ₄(0). This gives

    H(d)=[θ₁′(0)^2/π] θ₁(d)^3/[θ₂(d)θ₃(d)θ₄(d)],

and hence (6). It displays the actual generic even-spin spurious poles explicitly and gives the quadratic coefficient (2) immediately. In particular equality of spin numerators at a single attached point cannot be used to discard finite free-PCO sections. This identity is for the same selected matter allocation only.

## Appendix B. Absolute branch normalization and the co-moving local pullback

The opposite coefficients K and −K in stripped spin/vertical tests are **not** an equality of complete physical components. SWY (B.3) gives attached matter coefficient 1/(2√α′) and the ghost-only coefficient −1/4. The free matter PCO's matching local OPE at v supplies another 1/(2√α′); the Pauli pairing of the tangent excited channels has magnitude four. The resulting attached-limit matter coefficient includes the *actual* normalized excited-twist covariance E_exc(u,v,t)/α′, from D373 TWIST §3. It is not universal: the covariance varies with both spectator and marked arc. The ghost-only branch instead multiplies the unexcited twist density and a different eta-xi/βγ kernel and form degree. No cancellation between the stripped K and −K is therefore inferred.

There is a distinct cancellation **within** the ghost-only branch on a particular compact moving section. As derived in the complementary D385 vertical calculation, attach one PCO at u and take the free PCO position a=v+d, d fixed relative to the moving BCC v. In the ghost-only part X_u, the φ charge −1 at the bottom v is balanced by +1 at u. The free horizontal X₀=c(a)∂ξ(a) and its pulled-back vertical term −da ∂ξ(a) thus share the same φ, ηξ, matter, source and local-coordinate factors. For the reduced primitive W=c(p)∂φ(p), the horizontal term has c(a)c(v)c(p); b_v contracts c(v) and b_p contracts c(p), leaving the annulus modulus ghost paired with the translation c(a). The vertical −da term on the v direction has da/dv=1, leaves c(v)c(p), and after b_p leaves the same modulus/translation pairing with c(v) instead. The translation zero mode is constant in the chosen flat coordinate. With the common horizontal/vertical form orientation, these terms have opposite sign. This verifies the local co-moving cancellation independently of the detailed ηξ kernel. It presumes the local antighost contours are around their own punctures, the PCO remains away from the contour, and the same local-coordinate data are used in the two pieces. The matter component has no analogous φ-balanced vertical insertion after replacing its free X₁ by ξ. Its remaining W response is (5), vanishing as d→0 in this compact section.

The latter limit cannot be used to declare the total decorated chain invariant: moving local-coordinate sections, the off-shell BRST defect of the BCC at h>0, the exceptional fields and the boundaries of the retained/plumbing cells still have to be matched. The calculation distinguishes a regular local co-moving primitive cancellation from the false assertion that the two unrelated stripped spin coefficients cancel at arbitrary free PCO locations.

## Appendix C. The stretched normal matter branch at h>0

In the SWY chart a normal-momentum top NS component at u arises from the common-DD stretched exponent, hence contains one χ_a. The matching free matter PCO in a normal plane has a single normal ∂X contracted onto that same opposite stretched pair, or the equivalent derivative of the DD classical harmonic solution; its expectation is linear in χ. There is no other normal ∂X operator in this particular component. Thus the product has an exact h=χ² prefactor (up to the fixed tensor contraction), in agreement with D373 SPIN §2 at the attached limit. The remaining classical normal factors are analytic in h on fixed compact cells by D373 SEPARATION. The positive local-coordinate radius compensation in D385 ANNULUS-UNIFORM controls the otherwise growing bare normal-order factor, but does not by itself bound all simultaneous source/plumbing collisions.

For a selected conjugate normal complex-plane allocation, the two tangent spin arguments remain x,−x, one normal spin argument is u−a=2x−d and the two other normal fermions unmarked. Thus the actual spin ratio in this branch is

    S_χ(d,x)=Σ δν θν(0)^2 θν(x)^2 θν(2x−d)/θν(d).          (7)

At d=0 it equals the D373 S_χ(z,0)=0. As a check, the same Riemann product for arguments (0,2x−d,x,−x) gives

    S_χ(0)=0,
    S_χ′(0)=−θ₁(x)^2 θ₁′(0) θ₁(2x).

The marked current multiplies each summand in (7) by Lν in (3); the corresponding marked sum Pχ satisfies

    Pχ(0)=0,
    Pχ′(0)=−Cχ,
    Cχ=Σ δν θν(x)^2 θν(2x) θν″(0)
       =θ₁′(0)[θ₁(x)^2 θ₁′(2x)−2θ₁(x)θ₁′(x)θ₁(2x)].

The last identity follows by twice differentiating the four-theta Riemann product in its first argument at (0,2x,x,−x). Odd spin still has at least four common-DD real zero modes untouched, excluding it in this component at generic d. These formulas test the regular normal matter channel at both zero and positive h, not an exceptional-mode inverse-power term.

At fixed compact annulus cell the extra h in this branch is decisive for the half-order count. With R=w†w, a=g_B/(16π³), and the actual leading SWY saturated distribution, Z=hR is independent of aR² and has Gamma(3,1) law. Therefore

    ⟨g_B R h⟩ = 3 g_B,

whereas the possible unmarked annulus constant g_B R has size √g_B. Even after multiplying by the one nonzero bare V disk factor y=1/g_B, the displayed regular normal term is O(1), below the target √y. The two-bare-disk enhancement has already been excluded in D383 by the actual pure U disk calculation. A finite analytic extra h from the tangent branch's classical normal-order factor has the same suppression. Finite logarithmic variants at worst give ordinary powers times logs, still below the enhanced target. A moving singular collar or inverse h from an unmatched retained projection is not covered by this compact result; such a denominator must be separately transported/removed. This is why the compact normal matter branch cannot hide an extra half-order term by an elementary failure of the h=0 spin cancellation alone.

## Appendix D. Direct check for the propagating physical scalar on the regular attached horizontal cell

This is separate from equating the physical wave to a background derivative. [Agmon et al. 2205.00609](https://arxiv.org/pdf/2205.00609), (A.29–31),(2.75–76), give the ordinary finite-momentum NSNS picture-(0,0) matter representative

    e_MN(q) (i∂X^M + q·ψ ψ^M/2)
             (i bar∂X^N + q·ψbar ψbar^N/2) exp(iq·X).

Choose an on-shell soft ray with finite transverse scalar polarization as in D314, at strictly separated compact moduli and fixed local radii. At q→0 the matter part contains no fermions: it is a symmetric metric tensor insertion in the actual BCC bosonic path integral, not a claim about the derivative of its partition function. The ghost terms generated by the coincident PCO action have positive total φ charge relative to this matter representative (the local c∂ξ term on a c(-1) state vanishes; the eφ T_F part gives matter at φ0, while the e^(2φ) ghost branches give positive φ). Both BCCs are attached picture-zero open states; their only alternative ghost branch in SWY B.3 likewise carries positive φ. With annulus φ anomaly zero and no unattached PCO in this particular chart, only the three matter branches contribute to the horizontal form.

At h=J=q=0 the matter scalar insertion therefore supplies exactly the *same* tangent spin numerator S(0,x) as D373; its altered compact bosonic correlator multiplies this spin numerator and does not change its zero. The normal stretched matter branch has its explicit h factor. For any fixed bounded smooth compact cell with distinct positions the finite-q free-boson contractions are analytic on the soft ray, and the other NSNS matter terms carry positive powers of q, so the actual physical NSNS soft-wave horizontal contribution at the nominal annulus g_B R grade vanishes. The full odd spin sector of this selected chart does not restore a q⁰ term: at h=0 the ordinary attached BCC matter is tangent, and the scalar's q⁰ term has no DD fermion; its positive-q terms have at most four of six DD fermions. An ordinary finite-q conventional RR scalar has bispinor proportional to q·Γ times the smooth potential polarization (Agmon A.31–34; D383 DILATON-BACKGROUND Appendix B), and applying the finite remaining picture operation on a separated compact cell cannot introduce 1/q. Its projected horizontal contribution is likewise zero in the ordered q→0 limit in that chart. This test does not cover the pure RR disk special tadpole, which is treated separately.

Thus for the elementary **ordinary two-BCC annulus in the attached horizontal chart**, the soft-wave zero is not just a formal constant-background derivative. It follows from the actual finite-q representative and the exact flat spin sum, under the fixed regular-cell and order-of-limits assumptions. This still leaves the Chern/ghost-dilaton transport, non-primary local coordinate terms, and all vertical/plumbing companions. In particular this argument cannot move a soft limit through inverse-propagator quotients or infer the global physical U source merely from the attachment choice.

## Appendix E. Where attaching all hard PCOs is and is not count-compatible

For this ordinary all-NS annulus the required number of PCOs is n_o+2n_c−2χ. Since χ=0, attaching one to each hard boundary NS vertex and two to each hard NSNS puncture uses exactly that count. This is a local compact section, not automatically a gluing-compatible assignment.

For a separating closed NSNS seam, the daughter disk has χ=1 and one additional closed internal end, hence its required count is precisely n_o+2n_c of its hard vertices. The internal closed state can remain standard (−1,−1) without transferring a hard attached PCO just to satisfy the count. The same is true for an ordinary nonseparating NS open sew (cut annulus to disk, adding two NS open internal ends). But a **separating open disk bubble with a single NS seam** needs n_o+2n_c−1 PCOs: one fewer than the hard-attached count on that daughter. Thus a PCO has to be transported across/matched to the seam, and cannot be left attached to every hard state on that disk. A nonseparating Ramond open sew similarly adds two internal picture −1/2 ends, so the disk requires one fewer PCO than the hard-attached count; the sewing operator contains the extra picture change. These are the count-level reasons that the ordinary compact attached zero does not propagate to the entire amplitude. They identify the open separating and Ramond/exceptional seams as concrete sites where the D385 finite primitives and lower disk contact tests have to be used. Count compatibility on the other seams is still not proof of compatible state, local-coordinate or source transport.
