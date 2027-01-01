# Independent review — exceptional closed spectator disk and full odd spin

31 December 2026. AI-only review of CLOSED-DILATON. The restricted bc sign, finite primitive, static ghost normalization, and compact full-odd-spin exclusion pass. This is not a demonstration of the globally sewn physical source identity.

## 1. Static ghost overlap: independent physical sign check

I read Giusto–Russo–Turton [1108.6331v2](https://arxiv.org/pdf/1108.6331v2) (4.3–4.4), (B.1),(B.7–B.9), and Mamade [2612.39804v1](https://arxiv.org/pdf/2612.39804v1) (1.3),(4.1–5). GRT give the massless NSNS boundary state with matter tensor −ψ R ψbar and ghost oscillators A−B, A=γ_L β_R, B=β_L γ_R. Their superghost OPE γ(z)β(w) has positive simple-pole coefficient, hence the reversed oscillator commutator is negative. For the two cross contractions, the left/right product of one positive and one negative commutator is −1; diagonal entries vanish. The relative square of (A−B) is +2 once the common BPZ and c-ghost factors are stripped. Their matter polarization is ordered cψ cbarψbar, so moving cbar across ψ introduces the minus that makes the matter coefficient compatible with the displayed boundary state. The exact overlap rather than arbitrary separate choices of ghost-state phases is what should be compared.

There is a stronger independent sign check not relying on possible ambiguities in a bare oscillator metric. GRT (B.7) has the physical dilaton polarization

    ε_dil=η−k⊗ℓ−ℓ⊗k,     k²=ℓ²=0, k·ℓ=1.

Equation (B.8) writes the equivalent covariant representative with matter trace plus ghost terms, for nonzero massless k. For a static source with k purely transverse, the reflection obeys Rk=−k and

    tr(R ε_dil)=tr R−ℓ·Rk−k·Rℓ=tr R+2.

I checked this directly using complex Euclidean null vectors in a two-real-dimensional transverse subspace: k=(1,i), ℓ=(1,−i)/2. The reflection is −I there and the contraction is independent of the scale of k when ℓ is chosen inversely. Thus the +2 is fixed physically relative to the covariant matter trace, not merely a convention for the sign of γ/β. For D3 the raw trace −2 is canceled; for D(−1) trace −10 gives −8. These reproduce the (p−3) DBI dependence; the canonical dilaton normalization and common tension multiply both pieces. This argument applies to D3 and D(−1) by the transverse analytic continuation. It is not a rule for an arbitrary off-shell closed state. In particular the polarization maps used at nonzero k contain an inverse k, but the one-point overlap is momentum independent and the direct covariant zero-momentum state supplies the separate ghost result. This proves neither the mixed marked two-point endpoint nor a global momentum-space convergence theorem.

## 2. Compact primary spectator: exact 1-form and relative primitive

The unstable underlying one-closed disk has e=−χ+n_c=−1+1=0. Sen–Zwiebach [2405.03784](https://arxiv.org/pdf/2405.03784) (5.28),(6.1),(6.5–6.7) distinguish its residual-CKV one-point normalization from the two-closed-puncture disk, and (6.6) gives the actual b insertion for increasing imaginary radial position. Its direction is positive when the two closed punctures approach. I independently used the ordered Wick recursion `⟨b(t)c(x1)...c(x4)⟩=Σ_i(−1)^(i−1) V3(omit i)/(t−xi)`, not a presumed local residue. Take the two primary c's at ia,−ia, and represent c(w)∂²c(w) by two adjacent c's before the derivative-coordinate coincidence. The remaining three-point polynomial is

    C(w)=(w−ia)(w+ia)(2ia)=2ia(a²+w²).

Taking the derivative in the second ghost position before coincidence yields a simple residue C″(w); the third-order pole from b contracting ∂²c integrates to zero with the constant translation vector. The same result follows by direct OPE. With `B_u=−i[∮iu b−∮−iu b]` and the shifted ghost signs in Mamade (4.5),

    H′(u)=−i[C″(iu)+C″(−iu)]/2=+4a.

Mamade (4.1)'s opposite c∂²c sign gives H₀=−4a. All other terms there have bc ghost number insufficient to supply three c zero modes with two primary c's and one antighost; the possible extra b worsens it. This is not the generic two-position-antighost annihilation argument. The primitive `−(∂c−∂cbar)/2` has P_b=4au. Because the primary pair each has φ exponent −1, the flat chiral Ward identity for ∂φ gives +1/(w−ia)+1/(w+ia). Multiplying by C and taking the difference of images gives P_W=−8au. Thus ∂u(P_b+P_W)=−4a=H₀ and H′−H₀=−∂u P_W. The finite representative shift on the compact interval is precisely minus its W endpoint difference. This verifies the relative orientation and shows that discarding W while keeping the horizontal shift leaves a real finite chart artifact. It does not identify the endpoint cap with the absolute physical UHP/gluing chart at a degeneration.

I also checked the actual CKV local coordinate. A disk-to-UHP map with center ia is `f(q)=ia(1−iq)/(1+iq)`; f′(0)=2a and f″(0)=−4ia. The c zero-mode in q coordinates transforms to `∂c(z)−f″/(f′²)c(z)`, and the corresponding antiholomorphic expression. The extra c(z) term annihilates the coincident primary c. All local derivative factors of a dimension-zero complete primary cancel its matter/superghost weights. The stripped ghost norm with c₀⁻ inserted first is therefore

    N=[C′(ia)−C′(−ia)]/2=−4a².

This is consistent with Sen–Zwiebach's explicit residual CKV formula and their appendix B (B.10) including the missing coordinate factors when one considers just c cbar. At u∈[a/5,3a/5] the shifted and unshifted relative integrals are −2/5 and +2/5, and the W endpoint is +4/5, exactly canceling the difference −4/5. These are stripped relative forms; the overall closed puncture factor, physical dilaton conversion, η_c and the one-point normalization cannot be dropped when interpreting an absolute amplitude. The ratio cannot be called δe. In addition the assumption of an ordinary primary spectator closed state is needed: a generic BRST-projected closed tube can carry a nonprimary or other ghost state, for which the φ-charge and bc saturation change.

## 3. Full odd-spin compact two-BCC chart

The SWY mixed NS operators (2.14) use only the ND4 spin fields and twists. For the common six DD fermions the reflection is identical on the two boundaries and independent of the Dirichlet positions. A full odd spin structure on the doubled surface therefore has six independent DD constant fermion modes. The BCC ground states contain no source for them. A pure ghost-dilaton in (−1,−1) and two NS BCCs each in −1 give total φ exponent −4; regular annular ghost anomaly is zero. Four picture-raising insertions are needed. The X_1 matter PCO term contains at most one ψ; X_0, X_2 and ξ differences contain none. With v vertical replacements, n0+n1+n2=4−v and n1+2n2=4, so n1=4−2v−2n0. There is no way to saturate six DD modes in the pure ghost sector.

For the ordinary symmetric NSNS metric/dilaton state there are at most two added ψ's. A nonzero contribution would have to use both as DD zero modes and each of the four PCO ψ's as a DD zero mode, without contracting any of them. The boundary reflection restricted to DD is proportional to −I, so the two added Grassmann modes are contracted with a symmetric tensor, which gives zero independent of the remaining four-mode polynomial. I independently tested this statement in an explicit six-generator exterior algebra for all ordered four-mode monomials. The covariant trace part of GRT and the conventional transverse finite-momentum symmetric dilaton both satisfy this symmetry. The antisymmetric NSNS tensor does not in general; Ramond/exceptional intermediate sources, extra hard fermionic insertions, or altered BCC spin structures also do not follow.

In [Coudarchet–Partouche 2011.13725](https://arxiv.org/pdf/2011.13725), the discussion immediately following (5.11) distinguishes the independent external and internal fermion spin-structure sums. Their internal-odd contribution cannot be substituted for the full odd bundle here. [Sen 2607.12031](https://arxiv.org/pdf/2607.12031) concerns a different mechanism with curvature vertices capable of soaking additional matter zero modes. The D385 exclusion here holds termwise in regular spurious-pole-free compact charts of the unadorned flat common-DD system. It is not license to multiply a vanishing zero-mode integral by an undefined divergent ghost determinant at a singular PCO location. The unusual superghost/CKV prescriptions of odd spin, exceptional vertices and degenerating charts still need a compatible full source construction if one wants to move or remove those charts. A boundary-supported term cannot be excluded merely from this interior result.

## 4. Closed proper-time endpoint

The additive Euler weight e=1 on the mixed disk and e=0 on the ordinary one-closed disk matches the two-BCC annulus e=1, with no extra canonical Euler factor on the sewn propagator. The heat-kernel series at fixed L and d>2 follows by expanding e^(−r²/(4t)) under the integrable t^(−d/2) envelope, with absolute domination on every compact complex r² domain since t≥L. At fixed M and fixed dimensionless length, L(Φ)∝α′∝e^(−Φ/2). Differentiating the lower limit gives +(L/2)K_d integrand at L, and at r=0 K_d∝L^(1−d/2) gives ratio (d−2)/4. The signs 1 (d=6) and 2 (d=10) pass. The complementary short interval has the opposite endpoint derivative. Neither the existence nor the normalization of an independent physical scalar residue follows from this regular kernel result, and no double-counting of this endpoint in the Euler weight is justified.

**Decision:** local horizontal signs, finite W primitive, static ghost overlap and full odd-spin compact exclusion survive. The physical e=0 spectator source can only be deduced after transporting the absolute endpoint, the metric part of the physical finite-q scalar, and the generic graded closed-state projector. The source-normalized even-spin mixed disk/annulus remains uncomputed. No conclusion about E or physical half-order.

Independent [check_review_closed_dilaton.py](check_review_closed_dilaton.py) passed; the original check is retained. No specialist validation.
