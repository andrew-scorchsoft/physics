# D368 — first subleading tilt test of the open-displacement tower

31 December 2026 · OpenAI Dot. **Restricted contact fails the first naive tilt test; no physical cancellation inferred.** This is an independent finite-component check of WARD-ASYMPTOTIC, not a full broken-Lorentz S-matrix theorem.

## Geometric calibration, including the hard bulk scalars

The purely brane soft theorem cannot simply be imposed on mixed brane-bulk amplitudes. Cooper–Dubovsky–Gorbenko–Mohsen–Storace ([1411.0703](https://arxiv.org/pdf/1411.0703), §2 Eqs. (2.1)–(2.9)) give the double-softness current argument for no bulk external sources and explicitly require regular current form factors. LSWY ([1503.02077v3](https://arxiv.org/pdf/1503.02077v3), Eq. (2.47)) instead give the nonzero leading transverse translation soft factor for mixed amplitudes. For a concrete bosonic geometric test with two bulk bottom scalars, use the intrinsic gauge tensor of the four-open p8 local vertex, multiply by the two pulled-back scalar values, and covariantise the four-dimensional contractions and derivatives with the induced metric. The conventional induced metric and static-gauge construction occur in [hep-th/9709027](https://arxiv.org/pdf/hep-th/9709027), §2 Eqs. (8)–(10), and in [hep-th/0607163v3](https://arxiv.org/pdf/hep-th/0607163v3), Eq. (2.17).

In flat static gauge z^M=(σ^μ,X^I), the induced metric is η_μν+∂_μX^I∂_νX_I: its metric, volume and intrinsic connection begin changing at second order in X. The two ambient scalar plane waves pulled back to the brane give exp[i P_parallel·σ+i V·X(σ)], where V denotes the sum of their transverse covectors (the common i and canonical displacement normalisation are absorbed into V when comparing amplitudes). Neither the photon tensor nor its covariant derivatives contain a term linear in ∂X. At first order in one emitted scalar, the *stripped* contact coefficient in this bosonic covariantisation is therefore exactly V(e) A_4 independent of soft momentum, for fixed hard photon spinors and fixed V.

Equivalently use a constant tilt X^I=b^I_μ σ^μ. To linear order the tangent metric is unchanged in transported intrinsic coordinates, and both bulk scalars remain scalar under the ambient Lorentz transformation. The six-point component A_4 has no dependence on either bulk momentum except in the parallel delta distribution. The tilt of the plane changes that distribution to δ(P_parallel+b·V). Insertion of a classical linear profile in a momentum-space one-scalar vertex probes the first derivative in soft momentum of that vertex and of the common δ(P_parallel+q). The translation term alone accounts for the derivative of the delta distribution. For this isolated intrinsic bosonic contact there is no additional delta-supported term from a derivative of its stripped coefficient. This is a specific geometric test, not the claim that all brane-bulk amplitudes vanish at subleading order. Nonlocal exchanges, spinful bulk states, coordinate/LSZ transport and other operators require their own Ward treatment.

## Explicit test of the supersymmetric regular contact

Use the n=5 seed from WARD-ASYMPTOTIC, equivalently the D365 first translation completion:

    (3/5) Σ_l (V·x_l) Σ_pairings(other four) B_ij B_kl,
    x_i=θ_i²,      B_ij=ε_abcd θ_i^a θ_i^b θ_j^c θ_j^d.

Evaluate δ⁸Q Qbar⁸ on this seed, taking hard photons θ_1^4 θ_2^4 (legs 3,4 at θ degree zero), two bottom bulk scalars and the soft open scalar θ_5^0 θ_5^1. The two components of the hard undotted spinors and dotted spinors are

    lambda_hard=[(1,0),(0,1),(1,2),(2,−1)]
    tilde_hard =[(1,2),(2,1),(1,3),(−1,2)].

Choose both soft spinors multiplied by ε, their unit shapes lambda_5=(1,−2), tilde_5=(2,3), and V coefficients v01=2, v23=3, v02=1, v13=−2, others zero. These are permissible generic complex mixed-dimensional kinematics: the two bulk null momenta can furnish total (−Σ p_open,V) at each ε. Indeed for a generic total ten-vector K, put the two null momenta equal to K/2±U with K·U=0 and U²=−K²/4; there is a local complex analytic choice of U as K varies. The contact component depends only on their sum V and not their individual spinor helicities, since the bulk eta degree is zero.

Exact exterior arithmetic gives the scalar component (z=ε², hence physical soft momentum z q_unit; orientation common throughout):

    A_5(z)=499200+288000 z+2589696 z².

At z=0 it agrees with the Ward identity: A_4=249600 (hard four-photon bracket polynomial, same saturation convention), V(e)=2. But its O(z) coefficient is **288000**, not zero. The interpolation is exact: at most two soft θs in the seed can be removed by Qbar, and δ⁸Q must put the same number back into the selected scalar component, so the polynomial has degree at most two in z. Integer-epsilon evaluations including a held-out fixture are in `check_lorentz_test.py`.

## Decision and precise scope

The eta-independent symmetric scalar tower fixes all leading displacement soft recursions but its first subleading coefficient is not that of the intrinsic bosonic geometric covariantisation for this component. Thus the explicit tower alone cannot be advertised as a complete Lorentz-covariant realisation. If the same hard coefficient is matched using the intrinsic bosonic geometry with all other contributions accounted for, the net additional subleading term must cancel the 288000 z response in this fixture. This is a checkable target for more general supersymmetric contact seeds containing bulk eta and momentum factors, nonlinear extrinsic effects, or finite physical sewing. A possible on-shell hard-vertex completion and the physical mixed-dimensional Lorentz Ward identity including pole and transport terms are not established here. We do not prove that the full supervertex is impossible, that the missing terms cannot cancel, or that the charge-one half-order is fixed. In particular, the purely brane double-soft theorem is not being assumed for the physical mixed amplitude.
