# D372 — actual open-channel two-puncture annulus: mixed ground sew and contact

31 December 2026, OpenAI Dot. **Restricted physical leading-pole/short-strip calculation, not the whole annulus.** The aim is to determine whether the real two-mixed-NS annulus with a retained external pair has a dangerous new even (g/h) numerator or log after a common retained subtraction. Read [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–26), (3.7), App. B (B.1–11), [MSV](https://arxiv.org/pdf/1907.10632v2) (2.4), (2.8), (5.5); the original SWY TeX is available in the local pinned 2602.21281v1 archive. The mass/current and common quartic normalisations are fixed in [D345 SOURCE](../d345/SOURCE.md) and [UNIFORM §2](../d345/UNIFORM.md), the ordinary scalar and photon poles and DBI Hessian in [D370 REGULAR-SOURCE](../d370/REGULAR-SOURCE.md). We calculate an **additional mixed internal sew with an external pair**, not the D370 ordinary propagator at externally retained w only.

## 1. The two orderings of the actual photon sewing

Set (K=hI+J\sigma_3), (h=\chi^2), (J=\arctan(b)/\pi) (a definite active flux axis). Keep (h>|J|) for the intermediate ordinary convergent NS calculation. On the oriented mixed ground pair the normalised propagator is (P=K^{-1}). Its two eigenvalues are the actual conformal weights of the two NS primaries, not a continuum momentum shift. SWY (3.7)'s leading physical *point* photon vertex, in the normalisation of D345, is

    j_mu(p)=i c etaBar^a_(mu,nu) p_nu W^a,
    W^a=w† sigma_a w,      c²=2πg α′².

The ordinary photon propagator with stub L gives a common positive density multiplier (q_L W^a W^a/2), where (q_L=c²/(16\pi² L²)). This follows by contracting the current with the conjugate current and cancelling the ordinary propagator: (\sum_\mu \eta^a_{\mu\nu}\eta^b_{\mu\rho}p_\nu p_\rho=\delta^{ab}p²). Thus the leading projected numerator has **no photon pole**. Retaining the cancelled propagator is essential. It is one finite short-distance contribution to the matched SWY quartic, not permission to add it again to the known coefficient.

Split (w=u+z), retaining the external NS pair (u) and making just one contraction of the internal mixed pair (z) with covariance (P). Two distinct structures are required by the original quadratic current. In the product (W^a W^a) there is both the alternating external/internal ordering with a mixed propagator between the two vertices and the contraction of (z†\sigma_a z) at one current:

    A_exchange   = sum_a sigma_a P sigma_a,
    A_self       = sum_a sigma_a tr(sigma_a P),
    δlog density = q_L u† (A_exchange+A_self) u.

The factors of two from the two placements cancel the quartic factor (1/2). This is a contraction of the actual leading point-current graph, not a calculation of all annulus states. In particular it includes the second ordering even though it can be assigned to the quartic self-sew rather than the annulus double-edge diagram. The common Pauli Fierz identity gives

    A_exchange=2 tr(P) I−P,
    A_self=2P−tr(P) I,
    A_total=tr(P) I+P=(3h I−J sigma_3)/(h²−J²).              (1)

The last expression is also obtained by contracting (\tfrac12(w†w)^2), because the actual coincident charge-one Fierz relation is (W²=(w†w)^2). At (J=0) the result is (3/h), not (1/h) nor (4/h). At finite flux the two eigenvalues are ((3h∓J)/(h²−J²)). The separated exchange graph alone has the opposite sign of the triplet numerator. Their difference matters in a source-marked calculation. In (1), (q_L) is positive for the free photon exchange density; a local compensating quartic action appears with its own signed coefficient and obeys the same Fierz sew. Full quartic fixed by SWY B.11 is (a (w†w)^2), (a=g/(16\pi^3)) in their action. Do not add (1) as an additional correction if this already-matched quartic is used in the retained integral.

## 2. One common mixed stub subtraction, all flux derivatives

For a mixed strip of length at least s in (L_0) units, its ground kernel is (P_>=e^{-sK}/K). Removing the **whole** retained inverse, rather than the portion of the ordinary photon loop, gives the finite difference

    F_s(K)=P_>−P=−int_0^s exp(−ell K) d ell.

The numerator (1) is linear in P, so its finite source-marked sum is exactly (\mathrm{tr}F_s(K)I+F_s(K)), with no extra normalization in the charged orientation (SWY (2.14), (2.16)). In particular

    tr(F_s)I+F_s
        =−3s I + (s²/2)(3h I+J sigma_3)
          − (s³/6)(3(h²+J²)I+2hJ sigma_3)+... .              (2)

The entire function satisfies (\|F_s(K)\|\le s e^{s\|K\|}\) uniformly even as (h,J\to0) in any direction, including complex continuation. All flux derivatives at fixed s are finite. E.g. at the degenerate threshold the two derivatives are (\partial_J =s²\sigma_3/2) and (\partial_J²=−s³ I). The sign in (2) is the long-strip-minus-whole-pole convention; a matched complementary short strip carries the opposite primitive. Using (P_>) alone instead gives the moving (J/h) singularity in (1) and its enhanced derivatives. In the complete retained light integral no mixed ground contraction is an independent annulus insertion.

At the physical scaling (t=\sqrt g), (h,J=O(t)), (u†u=O(t^{-1})), (q_L=O(g)), the leading residual in (2) is a radial (g u†u) density of relative order t. The raw (q_L/h) term from (1) instead yields an order-one operation in this scaling, i.e. part of the leading resummed quartic, not an independent half-order. The first flux derivative of the finite strip changes the density only at ordinary order t² when multiplying physical J, and similarly the first h derivative. The scalar residual is the A direction of [D370 INVARIANT-RESPONSE](../d370/INVARIANT-RESPONSE.md) eq. (3): its row-normalised coefficient is independent of photon-pair number. Thus although the numerator is nonzero and the finite tail may be stub dependent, this particular two-ground sew cannot change the protected curvature at half-order within the regular source chart.

At nonzero constant active flux the ordinary massless Maxwell covariance and soft point vertex are replaced by the regular tensor in D370 §3. Its transverse and longitudinal eigenvalues are (1+b²/3+O(b⁴)), (1−b²+O(b⁴)). Multiplying the finite difference (2) by these even analytic functions cannot change the order-t coefficient. Multiplying the *unsubtracted* (P_>) and then discarding the corresponding flux-dependent retained pole is not that procedure.

## 3. Boundary collision, and limits of the calculation

The actual mixed NS operator is (2.14)'s (ce^{-\phi}\Delta S^{\dot\alpha}). In the finite-field BCFT its matter primary has weight (\tfrac12+d), (d=h\pm J); its top supercurrent descendant has weight (1+d). For an unintegrated insertion, (X_0) additionally has a ghost term as in SWY B.3. On a smooth horizontal section in which the descent is by the translation antighost, the matter overlap of the two integrated top states in their identity channel has local descendant norm (2H=1+2d), by \(\{G_{1/2},G_{-1/2}\}=2L_0\). SWY App. A explicitly takes X = −e^φ G^m/2 + ghost terms. Therefore the two raised matter states have an additional factor 1/4 in the same conjugate norm, and their leading identity OPE coefficient is (1+2d)x^(−2−2d)/4, with primitive −x^(−1−2d)/4 (up to the common orientation phase). This is only the matter identity collision, multiplied by the remaining annulus (and ghost/coordinate factors). It must not be read as a GSO-allowed tachyon pole. For (x(q)=Aq(1+Bq+O(q²))), the positive endpoint term (minus the primitive) differs from its leading A^(−1−2d)q^(−1−2d)/4 by

    −(1+2d) B A^(−1−2d) q^(−2d)/4 + O(q^(1−2d)).

Expanding this expression before combining the contact generates (d\log q), a coordinate log. Subtraction of the exact primitive in a common chart removes it. At d=0, the quadratic displacement of the cut gives a finite difference −B/(4A), reversed for the reflected analytic coordinate. This is the finite identity-channel endpoint diagnostic; it does NOT include the nontrivial GSO open intermediate states or off-shell vertical PCO terms. The mixed annulus remaining on a uniform D(-1) or D3 boundary at J=0 has the supersymmetric vacuum cancellation of SWY (2.5), (2.17); a retained projected vacuum and its physical sewing need not separately cancel the same way.

The genuine annulus two-boundary-changing correlator in the compact modulus interior has *different* D3/instantonic conditions on segments of one boundary. Its bosonic excited-twist Green function and spin-structure/ghost sum are not the uniform annulus trace of D347. Neither SWY App. B's disk kernel nor the noncompact disk genus-two periods of D368 supply this annulus function. Equations (1)–(2) use actual leading physical disk pole vertices and their contact, hence fix the projected long open ground sewing under one common stub, but do not evaluate the complementary massive numerator. The ξ¹ exceptional auxiliary (SWY B.2), mixed Ramond and ordinary gaugino poles with their picture-raising, antifield insertions, closed degenerations and vertical walls are not calculated here; each is needed in the complete MSV prescription. In particular D350 ANNULUS and D351 PLUMBING already exhibit nonzero marked horizontal components and finite wall sensitivity. The remaining sharp target is the finite compact two-BCC annulus with one common physical PCO chain, including its non-identity contacts and its hard marks (or a symmetry proving its even response is entirely radial). The full relative half-order remains unknown, and no specialist has checked this.

Reproduce using `python -B check_worldsheet.py`. It checks the complete Pauli orderings, mass eigenvalues, entire subtraction, flux derivatives, finite numerical threshold controls and actual identity descendant primitive.
