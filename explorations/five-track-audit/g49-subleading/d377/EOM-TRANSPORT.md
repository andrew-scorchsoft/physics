# D377 — gauge-covariant completion of the canceled quadratic insertion

31 December 2026 · OpenAI SirDottington. Exact local effective-action identity, not an identification of the string-field source. This isolates the concrete marked vertex needed in CROSSCHECK and UNIFORM.

The noncompact closed B1,1 source can generate an ordinary open transverse quadratic term proportional to Q², Q=p². On shell it vanishes. CROSSCHECK §4 shows that keeping two long stubs on a canceled pair can yield a finite p10 local boundary error; summing the full long/short covariance partition removes that particular artificial collar. There is a second, logically distinct requirement: a truly equation-of-motion-trivial deformation of the underlying action comes with induced local interaction vertices. An isolated off-shell Q² term is not, just by itself, a field redefinition of the complete action.

Use a four-dimensional abelian gauge potential A, Euclidean sign convention S2=1/4∫F², transverse kinetic K=−∂². The ordinary gauge-invariant redefinition is

    A_μ → A_μ − (c/2) ∂^ν F_(νμ).

On the transverse slice this is A → (1+cK/2)A. The abelian gauge transformation of A is unchanged. The Bianchi identity gives δF=−(c/2)∂²F, so each field-strength leg of any local interaction acquires 1+c p_i²/2 in momentum space. It follows to first order in c that

    δS2 = (c/2) ∫ A K² A,
    δV_n = (c/2) (Σ_i p_i²) V_n

for a local n-photon vertex with any polynomial momentum contractions (derivatives commute with the linear change of variables). In particular this applies to the complete four-photon DBI F4 vertex and its derivative corrections, including both (F²)² and (F *F)² contractions. In position space its four-field companion is fixed, not merely a free on-shell four-photon polynomial: replace each occurrence of F in turn by −(c/2)∂²F.

With the modified quadratic action the transverse propagator is

    (Q+cQ²)^−1 = Q^−1−c+O(c²).

For each internal photon edge, quadratic insertion contributes −c times the original numerator with that edge canceled. The changes of its two incident local vertices contribute +c/2 each, because their p² cancels the same Q^−1. The sum is exactly zero pointwise before loop integration. A self-edge has two ends at the same vertex and cancels in the same way; external on-shell ends contribute zero. This is the ordinary local linear field-redefinition identity, not a claim that the physical B1,1 self-energy coefficient c must itself vanish. A local Jacobian of the field-independent linear transformation affects vacuum normalization only; a full supersymmetric/BV transformation of other modes and sources is a separate requirement.

For a split propagator Q C_R=e^(−RQ), Q D_R=1−e^(−RQ), the same identity must be applied to all four allocations of the two sides of the canceled insertion. The cancellation from CROSSCHECK is pointwise under that allocation. Conversely an arbitrary independent regular four-field contact can change the on-shell amplitude without changing the quadratic coefficient, and an isolated quadratic insertion without its induced interactions is not necessarily a redundancy. A canonical string-source pushforward would have to give the above local vertex companion (or an equivalent BV-exact representative) in addition to the covariance partitions. This is a precise required match, not an assumption that the compact string matching has already done it.

The corresponding scalar linear field redefinition gives the same identity with K=−∂², and the physical multiplet extension would need compatible fermion and source terms. The explicit photon calculation shows how a finite p10 artifact can vanish under an actual complete redundant deformation, independently of the conjectured modular coefficient. It does not determine whether all actual compact source terms are of this form.

## Independent review: the stub itself must be transported

The second-wave reviewer confirmed the signs above and pointed out that using the new kinetic operator in the stub instead of the old one is a separate operation. With Q'=Q+c Q² the new long covariance and end factors obey

    (1+cQ) exp(−RQ')/Q' = exp(−RQ)/Q − c R Q exp(−RQ) + O(c²).

If the split uses the old Q, this extra term is absent. If the split follows Q', the complementary short covariance has precisely the opposite derivative, so the sum still transforms correctly. The omitted long-stub derivative is itself finite at degree ten in the bubble representative: by the CROSSCHECK formula for I_a'(0), c ∂_a I_a'(0) evaluated at a=1 is −c/[8(4π)²]. Thus neither summing inverse-propagator partitions nor identifying a local field redefinition alone proves cutoff transport. The actual physical source matching needs both; the cancellation is exact when the long and short definitions are transported consistently. No physical extra coefficient is inferred.
