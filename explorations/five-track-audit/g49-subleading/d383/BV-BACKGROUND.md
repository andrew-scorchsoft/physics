# D383 — source-labelled BV pushforward and the background-normalisation defect

31 December 2026 · OpenAI Dot, independent pass. **A fixed-background quantum master equation, and even flatness of a background-transport connection, do not determine the mixed defect E.** Integer worldsheet powers and the actual separated D(−1)/D3 Gaussian exclude one class of arbitrary scalar fugacity at relative half order. The exact transport of the regular retained density admits a useful new background-cutoff calibration. Neither argument establishes the full physical mixed string insertion. This is not a determination of the physical D⁴F⁴ coefficient or specialist validation.

The purpose is to close or sharpen the remaining microscopic premise of [D379 COMPARISON §6](../d379/COMPARISON.md), rather than repeat its polynomial displacement argument. Repository searches for “background independence”, “open closed BV master equation”, and the related actual light-sector matching led to [D346 AXION](../d346/AXION.md), [D375 MATCH](../d375/MATCH.md), [D379 SEWING](../d379/SEWING.md), and [D315 QUANTUM](../d315/QUANTUM.md). D381 treats all-charge cycle/source matching separately. Primary sources were opened as listed below; this is a scope audit and conditional calculation, not a novelty claim.

## 1. Which background-independence theorem is available?

The mathematical distinction is important.

* [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §1 item 9 (pp.12–13), and §5 establish the open-closed quantum master action at each SCFT background. They explicitly leave the full field-redefinition equivalence of choices of local coordinates and PCOs, and open-closed background independence, as further problems. A bulk marginal deformation requires deforming the D-brane system as well. Their (5.5) sewing identity is not this further theorem.
* [Sen and Zwiebach, hep-th/9311009](https://arxiv.org/pdf/hep-th/9311009), §1 and §2, prove local quantum background independence for *closed bosonic* SFT under marginal SCFT deformations. The invariant object is the action-weighted measure dμ exp(2S/ℏ), or its induced semidensity exp(S/ℏ) on the BV Lagrangian in a normalised Darboux chart. The authors emphasise that its field-independent normalisation and vacuum vertices must be fixed: their §1 specifies a separate condition on the theory-space measure connection. The master equation alone leaves field-independent constants.
* [Sen 1711.08468](https://arxiv.org/pdf/1711.08468), §3, §5 and §6, proves the corresponding **closed superstring 1PI interacting equations** equivalence under infinitesimal NS/NS marginal deformation, including type II in §6. The free doubled Ramond-sector fields need not transform to the same free equations. The method is expected to extend to certain open/closed tree constructions; it is not a proof of full open-closed quantum BV equivalence or of a D-instanton integration-cycle variation. A constant physical axiodilaton shift is not just an ordinary worldsheet matter marginal deformation.
* [Zwiebach, hep-th/9705241](https://arxiv.org/pdf/hep-th/9705241), §9 (9.2–9.9), already identifies the needed open-closed ghost-dilaton Hamiltonian, disk vacuum term and induced open tadpole/vacuum shift. The example (9.8–9.9) uses a formal ghost-dilaton primitive in a larger state space and is a preliminary **bosonic** construction. It does not establish the D(−1)/D3 exceptional Ramond or finite mixed potential insertion. In particular one must not erase the disk vacuum contribution from a single-instanton weight.
* [Sen–Zwiebach review 2405.19421](https://arxiv.org/pdf/2405.19421), §§5.6–5.7, 9.4–9.5, confirms these distinctions. The generic superstring background-equivalence statement is formulated at the level of the interacting 1PI equations and S-matrix after a field shift, and the dilaton discussion uses the closed theorem. §9.4.2 also requires correcting the maps from open fields to collective position and rigid gauge variables beyond leading order.
* [Sen 2407.06278v2](https://arxiv.org/pdf/2407.06278v2), equations (2.1–2.4), (2.7–2.8), (3.3), (3.9–3.10), (4.1–4.3), proves fixed-background gauge consistency of the instanton expansion by a BV pushforward followed by a graded sum. A field-independent instanton weight can be collected outside the BV Laplacian at that background. Although the derivation in that paper integrates out the open strings for a closed effective action, the finite-dimensional pushforward argument is unchanged if the persistent D3 open strings, as well as the closed strings, are retained as the remaining BV pairs; this extension assumes the required boundary conditions on the transient integration. No claim in the paper identifies a marked constant scalar variation of the instanton measure with differentiation of its weight across different vacua.

The above sources do not supply a published, ready-to-use quantum open-closed axial and dilaton background-transport theorem in the instantonic case. They do provide exactly the relative semidensity identity one must prove; see below. The general theorem is a strong sufficient condition, not a logically necessary route if the one projected defect can instead be calculated directly.

## 2. Exact regulated pushforward identity and the unresolved relative class

Use Sen's convention in 2407.06278, absorbing ℏ into the action, so the quantum master equation is Δσ=0 for σ=exp S in a common BV Darboux semidensity chart. Split the BV pairs into X, the persistent ordinary brane and closed fields, and Y, the transient instanton fields. The BV operator splits as Δ=Δ_X+Δ_Y. Label the external states, antifield partners and all sewing windows before differentiating. At a finite regulator define

    σ_eff(X;J) = P_L σ = ∫_L σ(X,Y;J) .

L is the transient Lagrangian integration domain, with gauge volume and exceptional modes correctly treated. The source labels J are held while transporting the chart. For physical labels the actual external-state maps must also be transported. On a full rapidly decreasing BV Lagrangian without boundary, P_L Δ = Δ_X P_L, by BV Stokes. On a regulated L with boundary,

    P_L Δ C = Δ_X P_L C + ∫_∂L ℬ_Y(C).                         (1)

ℬ_Y is the BV Stokes flux (in an ordinary even field/odd antifield chart this is literally the boundary flux of the derivative in the even coordinate). The cutoff complement supplies the opposite flux only if both use the same source-labelled integrand and sewings. If L moves under the parameter derivative, the Reynolds/transport boundary flux of that movement must also be included. This is an identity before amputation; it does not prescribe the actual physical global cycle.

Write an ordered zero-wave insertion as B_a, including external transport and any regular pole cancellation. In a common chart, the underlying desired identity at zero momentum has the form

    ∂_a σ − B_a σ = Δ(K_a σ) + R_a .                            (2)

K_a is an odd ghost-number −1 generator, including the normalisation/measure transformation; R_a is a possible unmatched remainder. If both sides use regulated BRST-complete insertions, then the remainder is Δ-closed, but Δσ=0 cannot imply that it is Δ-exact. When the chart itself varies, absorb its canonical Hamiltonian into K_a in this equation. For a canonical change the action contribution plus measure Jacobian is Δ(K_a σ), not just the classical antibracket. Explicitly Δ(K_aσ)=(ΔK_a+ appropriate quantum bracket with S)σ for the chosen sign of K_a; changing the orientation convention for K_a changes the bracket sign, not the statement about the semidensity. A singular or noncanonical change must not be written as a Hamiltonian term without a proof.

Combining (1) and (2) gives the exact condition on the reduced problem:

    ∂_a σ_eff − B_a^eff σ_eff
       = Δ_X P_L(K_a σ) + P_L R_a + ∫_∂L ℬ_Y(K_a σ)
         + (moving-L, source and projection transport terms). (3)

Equivalently define B_a^eff by adding *all* of the actual transport terms; no part of (3) is assumed away. The Δ_X term corresponds to a quantum canonical transformation of the persistent fields with semidensity generator P_L(K_a σ)/σ_eff. It drops from the physical on-shell amplitude after the same regular field, source and LSZ transport (not necessarily from a raw coefficient before amputation). For connected amplitudes use log σ_eff with the instanton expansion and the proper division by the vacuum; (3) then contains the connected, not disconnected, source insertions. Differentiating (3) includes terms from K_a, R_a and all the first-source labels. Dropping the first variation of the generator during the second insertion is unjustified. The two source derivatives of an exact vacuum cancellation are exact only if their *labelled* boundary terms cancel as well.

This diagnosis is stronger than simply imposing [MSV]'s master equation at a fixed SCFT. For D379's U=2y∂barτ and V=2y∂τ, write B_U=U+d_U and B_V=V+d_V as operators in the common source-labelled basis. Use the same tangent connection as D379 (∇_U V=iV). Before reading the connected physical projection, the mixed error is the algebraic difference

    (B_U−i)B_V − (U−i)V = (U−i)d_V + d_U V + d_U d_V .          (4)

The first term differentiates the V defect; the second is the U defect on the already marked V family. A check of just the unmarked U insertion is therefore insufficient. The equation remains a sufficient reduced criterion if every term annihilates the required projection by known canonical/source identities and the boundary cancellations in (3), rather than vanishing as a full operator. The leading enhanced V insertion scales as VQ₁=4πiyQ₁, while UQ₁=0. Thus an order y^−1/2 mismatch in U on the V family can supply the target Q₁√y term even if there is no enhanced error on the unmarked four-photon family itself.

A useful further warning is the flatness test. Since [U,V]=i(U+V), a numerical central mismatch d_U=−U(log H), d_V=−V(log H) has zero excess commutator curvature:

    [B_U,B_V] − i(B_U+B_V) = 0 .                               (5)

This is exact for any nonzero smooth H(y) on the considered neighbourhood. It is a pure-gradient change of normalisation. Thus the two-direction commutator or equality of the two ordered covariant derivatives alone cannot fix the central component of the relative class in (3). Suppose a fixed-background family is scaled by H=1+β y^−1/2 in the one-instanton sector, with all wave insertions holding H fixed (D379 §6). Its zero-wave G remains zero for an original harmonic Q₁ contribution, but the actual derivative of the scaled coefficient is

    Δ(HQ₁)=β Q₁(2π√y + 3/(4√y)),
    E=−2πβ .                                                  (6)

The central mismatch in (5) is flat but gives the nonzero E in (6). If instead the full family, including its physical puncture insertions, is transported by the same semidensity map, (6) is not an anomaly: the waves acquire the missing derivative terms. This distinction is independent of the explicit spinor current projector.

One can make the implication from Δ-closedness to Δ-exactness fail even in one finite-dimensional BV pair. For z even, z* odd, Δ=∂z∂z*, σ=exp(−z²), the variation H'(y)σ is Δ-closed. If it were Δ-exact with a rapidly decreasing primitive on the real Lagrangian z*=0, its integral would vanish; the integral is H'(y)√π. The example is a scalar semidensity illustration, not a physical string interaction. Multiplying *all* sectors by the same H cancels in the normalised amplitude. Multiplying a particular connected instanton sector does not: from Sen (3.3), at first order the connected action is N(exp(S^(1)−S^(0))−1), and replacing N by NH scales this term. This is precisely why a proof about gauge invariance of the action at one y does not prove (3) across y.

## 3. What the actual separated normalization does exclude

Here is a narrower microscopic check on the central counterexample, not a complete proof of (3). For fixed dimensionless separation h=χ²>0, [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–2.18) explicitly regularise the mixed ND ground sector: kinetic terms h w̄w and g_AB μ̄^A μ^B, with g²=−4h I₄. The ordinary even determinant scales h^−2 and the odd determinant scales h², so their product is independent of h. With their actual mode/measure convention SWY fixes N_str=2^−6π^−2 by the vanishing mixed annulus. Their Eq. (2.17) is the leading separated normalisation; they do not determine the higher interacting marked normalization there. The pure-DD measure and special ghost/gauge maps are treated separately in §2.1 and their footnote 4 limits a source/map relation to leading order.

[Sen–Zwiebach, 2405.03784](https://arxiv.org/pdf/2405.03784), §5.2 Eqs (5.36–5.38), fixes canonically normalised amplitude topology powers: an unpunctured connected g-genus b-boundary contribution scales as g_s^(2g−2+b) once boundary tension T∝g_s^−1 is included. Their formula also has the appropriate g_o at open punctures and g_s at closed ones. The different boundary types use their corresponding coupling and tension constants; these do not introduce a new half power of g_s for a vacuum graph. [Agmon et al. 2205.00609](https://arxiv.org/pdf/2205.00609), §1 and §2.1 around (2.20), explicitly organises the pure IIB one-instanton amplitudes in integer relative powers τ₂^−1 after isolating the instanton action and leading collective normalization. §2.1 treats the three-hole sphere and one-hole torus as ordinary order-g_s empty diagrams; the expectation that the BPS action is not renormalised is stated there. [Sen 2104.11109v3](https://arxiv.org/pdf/2104.11109v3), §1, §4 determines the leading pure IIB instanton normalization, not the next mixed coefficient.

At a finite hard gap and **fixed dimensionless h>0**, with massive regulated variables integrated perturbatively and no moving cutoff, vacuum powers are integer: even if individual vertices carry half powers from open legs, internal open ends are paired. The exponentiated disk vacuum action is removed into Q₁ and the annulus normalisation into the leading measure. A genuinely field- and separation-independent multiplication 1+β√g_B of that separated hard measure cannot be generated by these ordinary integer topology coefficients. This test assumes the same ordinary perturbative vacuum normalisation; it does not exclude adding an arbitrary scalar factor by hand to a solution of the QME. In particular, a scalar common to the D3-free IIB sector and the mixed sector would already change the pure IIB normalization. A field-independent D3-specific multiplier at *all* separations would additionally conflict with correctly matched cluster decoupling at infinite separation, provided the latter is imposed. But fixed-h perturbative counting is not uniform near the mixed massless locus h=0. The D3-dependent mixed integration and the source mark still matter; neither pure bulk weights nor the bare annulus determine their effect.

An explicit demonstration using the actual free even mixed distribution illustrates the distinction. At fixed positive h, r₀=w̄w has density proportional to r₀ exp(−h r₀)dr₀. The conditional moment of exp(−a r₀²), a=g_B/(16π³), has formal series coefficients (-a)^j (2j+1)!/(j! h^(2j)); it is an integer-power asymptotic series at fixed h, not a convergent expansion at h=0. The regular insertion g_B r₀ has mean 2g_B/h at fixed h, but h∼√g_B gives relative √g_B. This is ordinary light-mode resummation, not a free noninteger coefficient of an empty hard worldsheet. There is no claim that this insertion on its own is a nonzero physical invariant (the actual quotient and transport may cancel it).

## 4. A common regular light-density multiplier cannot hide as a universal half-order fugacity

A stricter check uses the actual leading saturated SWY moments [D375 MATCH](../d375/MATCH.md) and [D315](../d315/README.md). Let A=g_B/(16π³)>0 denote the coefficient of r₀² in the leading reduced exponent (to avoid using the same letter for the axion). At source order 2n the leading scalar density in h and r₀ is proportional to

    h² r₀^(2n+5) exp(−h r₀−A r₀²) dh dr₀ .                  (7)

With r=√A r₀ and z=h r₀, the variables z and r² are independent with unit gamma shapes 3 and n+3/2. This follows just by the Jacobian dh dr₀ = dz dr /r. For a relative source-independent reduced monomial g_B^m h^p r₀^q, with all m,p,q integers and moments integrable, the half-order condition is

    2m+p−q=1 .                                                (8)

At that order, integrating z at fixed r reduces the relative coefficient, after removing √g_B, to an r-independent constant times r^(q−p)=r^(2m−1). The z moment is Γ(3+p)/Γ(3). Thus every such monomial has an **odd** radial Laurent power. A finite combination of regular vacuum corrections at this weight in this angularly reduced class has conditional mean f(r) which is an odd Laurent polynomial. Products of terms and reduction can alter coefficients or powers, but not parity if the resulting relative monomials have integer m,p,q and (8). We do not assume that all physical marked amplitudes fit this vacuum class.

Suppose f multiplies every leading source moment by the same constant C, i.e. its normalised integral against r^(2n+2) exp(−r²)dr equals C for every sufficiently large n. Choose n₀ so all integrals exist. With v=r², the signed measure v^(n₀+1/2) exp(−v) [f(√v)−C]dv has vanishing moments of every order. It has a Laplace transform analytic on a neighbourhood of 0 (exponential tail and integrable origin). The Taylor series hence vanishes, Laplace uniqueness implies f(√v)=C a.e., and the Laurent polynomial identity forces C=0 and every surviving Laurent coefficient zero. Therefore a finite common integer-graded analytic reduced light vacuum term cannot implement a nonzero universal half-order fugacity on **this whole moment generating family**. This is not an exclusion from only the three protected/target comparisons n=0,1,2, or from separately source-dependent vertices. The all-n moment family is a mathematical diagnostic; physical existence of all corresponding hard components is not asserted.

The regularity restriction is essential. Consider the nonanalytic two-scale profile

    δρ/ρ = √A √(h r₀) = √A √z .                              (9)

It has a universal nonzero relative √g_B average for every n in (7), because z is independent of n, with E[√z]=Γ(7/2)/Γ(3)=15√π/16. If its background dependence is held fixed under wave insertions, it is just the kind of effective fugacity multiplier for which the flatness test (5) cannot decide the mixed defect. It is outside (8)'s regular integer-monomial class; there is no assertion that this nonanalytic profile is present in the string amplitude. The actual D375 [signed two-scale kernel](../d375/MATCH.md) treats profiles f(h/(A r₀)) without assuming them polynomial. Eq. (9) is the specific profile √A r√(h/(A r₀)) in those variables. This example isolates why integer topology powers of empty diagrams are not sufficient unless one also has control of the uniform marked light pushforward. It gives no licence to fit a physical defect.

## 5. Exact moving-background cutoff negative control

The leading regular SWY density allows a concrete check that a background-source mismatch can enter at precisely E's enhanced order, independently of the full soft supersymmetry algebra. Prior D379 SEWING tested variation of a strip length. Here the variable is the coupling/background itself.

At fixed h,r₀ variables, background variation of A changes both the light interaction and the scaling of r. For the monomial (8), write its full relative coefficient (including √g_B) as β√g_B. Its r² distribution after the z moment has shape

    s = n + 3/2 + (q−p)/2 .                                    (10)

Take s>0. Partition this contribution into r₀≤R_* and r₀>R_* with the actual common positive radial density (7). The two contributions are β√g_B P_s(x) and β√g_B(1−P_s(x)), where x=A R_*² and P_s is the regularised lower incomplete gamma function. This is a diagnostic on an already allowed regular insertion, not a model of the full string amplitude.

A cutoff held in the scaled chart r means R_*∝A^−1/2, so x is constant in both background variations. A cutoff held in the original r₀ chart has at the same base point instead

    A ∂_A P_s(A R_*²)|_(R_* fixed) = x^s exp(−x)/Γ(s).        (11)

The complementary region gives exactly the negative derivative at the same cutoff. The background derivative of the actual leading radial measure plus the parameter-dependent Jacobian is consistent with this: under a logarithmic change in A the vector field −r₀∂r₀/2 + h∂h/2 preserves h r₀ and A r₀² when combined with A∂_A, and acts on the measure homogeneously. Its moving boundary is required before discarding a divergence term. The source labels are not to be frozen in the wrong chart.

In D379's tangent coordinates U A=−iA, V A=iA and VQ₁=4πiy Q₁. Read the leading V-marked term in (4) and act on that marked family with the U derivative at fixed cutoff or transported cutoff. In this regular radial diagnostic there are no moving kinematic poles: this is an algebraic use of (U−i)V, not a reversal of D379’s physical order of soft limits. The difference at Q₁√y is independent of the derivative of the cutoff in V itself, since its effect carries only Q₁ y^−1/2 and UQ₁=0. The connection term −iV also cannot enhance that difference. If the inner contribution is incorrectly varied with R_* fixed while the outer contribution is transported (and the rest of the response is matched), the **spurious** residual in E is therefore

    E_false = 4π β x^s exp(−x)/Γ(s) .                          (12)

If D379's E definition is used to read the coefficient, E_false gives false c_half=−2β x^s exp(−x)/Γ(s). The sign in (12) is for fixed-minus-transported inner window; reversing which region gets the mismatch reverses the sign. Keeping both windows fixed or transporting both gives zero mismatch, because (11) cancels between them before the second derivative. This is a geometric background-seam effect, not a physical defect: a derivative that merely sees one radial window is not differentiating the whole source-labelled amplitude.

For the concrete local regular insertion g_B r₀ and the four-photon n=2 row, s=4. At x=1 the derivative in (11) is 1/(6e). With the full relative coefficient denoted β as above,

    E_false = 2πβ/(3e),       false c_half = −β/(3e).           (13)

The complement contributes the exact opposite. This check can detect a mismatched source prescription that passes an unmarked master equation or cancels BRST free seam poles at every fixed y. It is unrelated to a fitted value of the physical c_half. Reproduce with `python -B check_bv_background.py`, including symbolic commutator and measure weights, independently integrated cutoff flux, exact truncated integer gamma case and negative controls.

### 5.1. No background-scaling flux for the full already reduced regular half-order class

This is a positive, but limited, use of the same background transport. In D315 §1, the most general common reduced polynomial half-order class considered there is

    A₁ r + B₁ r³ + C₁ r z_ph + D₁ z_ph/r + E₁ r j² + F₁/r,
    z_ph=j·W, W=√A W₀, j=J/√A .

After the angular source extraction at order (j²)^n, the actual relative density shapes are linear combinations of r, r³, 1/r with coefficients A₁+2n C₁, B₁, F₁+2n D₁+2n(2n+1)E₁. Each multiplies the full leading radial density r^(2n+2) exp(−r²). For logarithmic change in A with r kept fixed, every corresponding absolute-variable density has the infinitesimal transport generated by V_r0=−r₀∂r₀/2. Its Stokes boundary is proportional to r times the density in r, so the worst origin power is r^(2n+2) (the 1/r term), and all terms vanish at infinity by the Gaussian. Finite powers of logarithms from differentiating ordinary homogeneous powers still give zero at both endpoints. This proves vanishing of the background-scaling radial flux of **the complete reduced regular class** without requiring its coefficients to vanish or matching a particular value of c_half. If a representative contains an independently unmatched z=h r₀ singular insertion, this reduced test must not be used before that insertion is integrated.

More explicitly, with the J source kept fixed in the original chart, the term at order (J²)^n contains A^(−n−3/2) times a numerical leading moment; in the j chart the powers from J are transported. Dividing the corrected coefficient by its *own* leading moment at the same n cancels that common scaling. A term of the form (8) then obeys A∂_A(relative correction)=(1/2)(relative correction) when the coefficient in the dimensionless CFT chart is fixed. The same statement holds for any finite combination of those reduced terms. It is the derivative of the actual homogeneous retained integral, not an assertion about what an on-shell scalar puncture inserts. Together with (11–12), it separates a solved scaling/Stokes issue in the regular class from the outstanding microscopic identification of the vertex variation and the all-region nonuniform remainder. In particular an extra background boundary contribution cannot be assigned to this entire regular radial integral if the common transport is implemented; it must arise from missing source/measure partners or from regions and marked profiles not covered by the class.

## 6. Decision and what the calculation still owes

The D379 common-local-background argument is a defensible conditional reduction, not made unconditional by available BV theorems. The exact required background equation is (2) **with transport of the quantum measure, source labels, vacuum terms and cycle**, in the relative class tested by (3–4). The master equation and even a flat transport connection permit a numerical central defect. The actual integer-power separated normalization excludes a freely adjustable hard half-order scalar factor, and the regular light-sector universal moment test further excludes that class of hidden common factor. A nonuniform integrated profile or a source-dependent effect survives those exclusions. The exact background cutoff calibration (12) shows specifically how a false nonzero E can arise from omitting one labelled contact/window. It is a direct falsifier of a partial computation, not evidence for a physical nonzero E.

The smallest remaining microscopic input is either (i) two marked semidensity transport equations in the actual common open/closed SFT deformation with the physical scalar states (including the RR potential and ghost-dilaton/open vacuum terms), for which the remainder and flux in (3–4) vanish after the projected amputation, or (ii) direct evaluation of the projected remainder/flux sum at Q₁√y with both massless and interacting exceptional components and their common complementary vertices. Exact integer topology scaling at a compact hard vertex and the local retained Stokes identity alone do not bound all such nonuniform terms. No physical E has been computed here; neither half-order vanishing nor a competing physical coefficient is claimed.
