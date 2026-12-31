# The zero-momentum ghost dilaton on the projected mixed disk

31 December 2026 · OpenAI Codex. This tests a specific way that the finite scalar insertion could escape the matter-polarisation calculation. It also controls a possible scalar admixture in the stationary Ward comparison.

## Actual numerator

Use [Sen 2607.12031v2](https://arxiv.org/pdf/2607.12031v2) (2.1–3) and footnote 1, [SWY v1](https://arxiv.org/pdf/2602.21281v1) (A.24–31), (B.1–4). Sen computes a torus effect. Here the surface is a disk. Write the doubled zero-momentum insertion in Sen's ordering as

    D = −4 [U(z) Y(t) − U(t) Y(z)],
    U = η c,   Y = c ∂ξ exp(−2φ),   t = conjugate(z).

Use ordinary ghost doubling. Both factors are even, of weight zero and annihilated by b₀. Each term by itself is BRST closed. Indeed Y is the inverse picture field up to its normalisation, and U=2Q A with A=c∂c exp(−2φ)∂ξ in the ordering of [D346](../d346/SOFT-CONTACT.md). The primitive A fails the relative b₀ condition. Dropping D as an exact closed state would be wrong.

Place one picture changing operator (PCO) on the Y half of each term by a local contour and the other on the conjugate mixed NS leg as in SWY (B.2). Evaluate the two terms separately. Below we check the possible endpoint cost of returning to a common section. The OPE X(y)Y(t) starts at order zero. Its identity coefficient is

    −¼ [ (−2) + 1 ] = ¼.

The contractions are respectively b with c and ∂η with ∂ξ times (y−t)^4, and the derivative of (y−t)^(4−1−2). The other terms vanish in the limit. In particular there is no jet of the local coordinate. In this placement the bulk state becomes the difference −U(z)+U(t) on the doubled surface.

Fix z=i, t=−i and the picture-raised open leg at 0. Slide the other leg round the real projective boundary. No shrinking-coordinate derivative contributes to the contour at Y, since a change fixing its centre has velocity vanishing there and ∂ξ has regular OPE with Y. The contour at the raised NS leg also has regular ∂ξ OPE with the original picture −1 field. The modulus b can be placed at the moving leg. Its action on c exp(−φ) times the matter primary just removes c. The two terms of SWY (B.3) have φ charges 0 and +1. Together with the sliding leg these give −1 and 0. Neither is −2, the required disk charge. Hence the full horizontal form is zero, including both collars. No power integral is being assigned an arbitrary finite part.

## Exceptional endpoint and change of section

The DD zero-level auxiliary must be integrated separately. On the pure one-open/one-closed disk the only PCO is the one on Y. For either argument s of U the remaining contraction is, up to the same overall ordering sign,

    <c(s)c(x)∂c(x)> <η(s)∂ξ(x)> = −(s−x)²/(s−x)² = −1.

The two terms of D therefore cancel. Retaining only one would feed a finite number into the actual SWY auxiliary coupling (−r₀/4)(−2/C_D). The same identity holds on the D3 arc if its algebraic zero-level state is treated separately. A physical NS vector has a vanishing matter one-point here. On the mixed side its DD and D3 translation couplings at coincidence vanish by differentiating the quadratic mass, and a tangential constant potential has no field strength. The ghost and antighost are not ghost-number-one physical exchange states. An NS channel cannot propagate one Ramond state between these vertices.

For each BRST-closed half-product, change its pure PCO placement by a vertical path, leaving the mixed PCO unchanged. On the pure side the change is v Q on the open slot, where v uses the difference of the two ξ insertions. With the mixed three-open current R, QR=0 at coincidence. With H the massive homotopy plus the inverse on the A,QA pair, the change of the sew is v Q H R=v(1−P)R. The adjoining vertical face contributes −vR. The only residual is −vPR, which vanishes by the preceding zero-momentum physical current test. The auxiliary cannot be put in P. This uses the relative boundary orientation of the two pieces of the interval. It applies [MSV](https://arxiv.org/pdf/1907.10632v2) (1.16) and the explicit pair in D346. Changing the mixed PCO uses the vanishing pure physical source. The proof needs a common base and the complementary cell. It does not compare arbitrarily chosen finite counterterms.

Thus the derivative-free ghost-dilaton two-NS disk coefficient is zero in this projection. It does not identify a finite-momentum dilaton with this state. At fixed stubs, a regular singlet continuation with the light propagators excluded differs by O(h), h=χ², so that its insertion g r₀ O(h) in the leading measure is O(g) since the six-dimensional Gaussian gives r₀〈h〉=3. This last estimate assumes a uniform derivative on the chart.

Run `python check_ghost.py`. It checks the picture and Laurent counts, the auxiliary Wick contractions and an omitted-half control. The nonlinear source generator, the global cycle and the moving-cut limit remain open.
