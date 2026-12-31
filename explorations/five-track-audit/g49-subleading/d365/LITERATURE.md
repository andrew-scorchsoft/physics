# D365 — source bridge, double anti-chiral scalar soft limit

Read-only primary-source survey and local comparison. 31 December 2026. AI review, not specialist-certified. This establishes a coordinate calibration and a plausible soft-reduction route; it does not compute the physical charge-one half-order.

## Strongest transferable formula

Derda, Helset and Parra-Martinez, [Soft Scalars in Effective Field Theory](https://arxiv.org/abs/2403.12142), section 4.1 equation (46), give the tree simultaneous double-soft massless scalar theorem with scalar, fermion and gauge external states:

    lim A_(n+2) = ∇̄_(j1 ∇̄_j2) A_n
                   + (1/2) sum_a [p_a·(q1−q2)/p_a·(q1+q2)]
                     R̄^(β_a)_(j1 j2 α_a) A_n(... β_a ...).

For two identical complex anti-chiral directions the antisymmetric curvature term vanishes. This is a real result about a general EFT, and suggests a way to remove arbitrary path dependence in the double-soft limit once the correct external bundle and finite subtraction are used. But it is **not** the D3 instanton theorem: the proof is at tree level, in a common spacetime dimension. The D3 bulk scalars have ten-dimensional momenta while brane propagators see their projection. The paper explicitly does not include the parity-odd scalar gauge kinetic coupling in its detailed proof: section 2.3 notes a separate metric g± = g ± g̃ for helicities. Constant axion F tilde F is a total derivative on the D3; physical LSZ has real metric y, and correct finite axion transport must be calculated, not inferred by using a complex kinetic normalization.

The purely scalar one-loop geometric-soft extension [arXiv:2504.12371](https://arxiv.org/abs/2504.12371) handles derivatively coupled scalar EFT, with IR/soft-limit commutation conditions. It does not establish an all-loop mixed-dimensional soft theorem, or SFT contact subtraction.

## Independent target normalisation: protected bulk coordinate result

Green and Wen, [arXiv:1904.13394](https://arxiv.org/pdf/1904.13394), eq (1.3), section 5 eqs (5.2),(5.7), and appendix C, use
    Z=(τ−τ0)/(τ−barτ0).
The local bulk moduli-space expansion yields
    δbarτ=−2iy0 barZ/(1−barZ).
Consequently:
    [barZ²]f = −2y²∂barτ² f − 2iy∂barτ f = 2 B1 B0 f,
    B_n = −iy∂barτ + n/2.
With barZ = i b T/√2, b=√2 κ10, this is [T²]f = −b² B1 B0 f.
The two anti-top amputated coefficient has the extra 2! factor. This independently matches D364/SOFT-HESSIAN.md; note the source's convention and disk-coordinate use.

The protected bulk MUV soft relations are A(...Z)|soft = 2 D A_previous and its conjugate 2 Dbar. These are local moduli-space statements (and their protected bulk equations concern special supervertices). They are not an evaluation of a full non-MUV brane six-point amplitude. In particular Appendix C's derivative dominance approximation for large-action holomorphic instanton derivatives cannot automatically be used for the opposite direction: ∂barτ exp(2πiτ)=0. Dropping connection terms precisely in that direction can remove all the sensitivity being sought. For f=q A(y), q=e^(2πiτ),
    B1 B0 f = q [(y∂y)^2 + y∂y] A/4.
On y^(−r), this multiplies by r(r−1)/4: zero at r=0,1, −1/16 at r=1/2. This is a filter for a coefficient which still needs a physical source calculation.

## Actual D3 and D-instanton inputs, screened

* [SWY 2602.21281](https://arxiv.org/pdf/2602.21281), §3 / eq(3.16) supplies the leading D3 charge-one four-photon amplitude including normalization. The four-source leading saturation alone is not the doubly anti-top-decorated source at relative half-order.
* [Lin–Shao–Wang–Yin 1503.02077](https://arxiv.org/pdf/1503.02077), §§2–3, classifies mixed brane/bulk supervertices and protected D3 differential relations. The D364/D310 exact local linear SUSY D-term construction leaves a six-point alternative at the unprotected derivative order. Thus the protected R²/F⁴ logic cannot select the half correction merely from an allowed amplitude.
* [Green–Gutperle hep-th/9701093](https://arxiv.org/abs/hep-th/9701093) and [hep-th/0002011](https://arxiv.org/abs/hep-th/0002011) provide the instanton zero-mode/source construction and D3 couplings benchmark. BPS one-source selection is not two-source selection. The full generating functional and finite sews must be differentiated, not just exp(2πiτ).
* [Agmon et al. 2205.00609](https://arxiv.org/pdf/2205.00609), §6/App D, treats bulk IIB D-instanton subleading worldsheet amplitudes, including vertical integration. This is a useful finite-boundary methodology, but the external state sector and brane denominators differ.
* [Sen 2002.04043](https://arxiv.org/abs/2002.04043) addresses D-instanton string perturbation zero-momentum ambiguities and non-Siegel contributions; [2407.06278](https://arxiv.org/abs/2407.06278) considers quantum BV elimination of transient open strings. These caution against inferring a physical zero by setting soft momenta to zero before the common finite hard subtraction.
* [Sen–Zwiebach hep-th/9411047](https://arxiv.org/abs/hep-th/9411047) establishes a bosonic closed string-field ghost-dilaton coupling theorem with geometric contact/boundary terms. [hep-th/9705241](https://arxiv.org/abs/hep-th/9705241) develops oriented open/closed bosonic BV. Neither computes the opposite-chirality RR/NSNS pair on the D(-1)/D3.
* [1907.01036](https://arxiv.org/abs/1907.01036) all-loop soft dilaton in bosonic closed string theory; [1610.03481](https://arxiv.org/abs/1610.03481) NSNS closed tree soft factors; [hep-th/0001016](https://arxiv.org/abs/hep-th/0001016) bosonic open loop divergences. None furnishes the finite IIB instanton axion/chiral source contact.
* [2111.03045](https://arxiv.org/abs/2111.03045), [2210.08000](https://arxiv.org/abs/2210.08000) geometric scalar/gauge connections underpin the general EFT theorem. [1204.4208](https://arxiv.org/abs/1204.4208), [1502.03810](https://arxiv.org/abs/1502.03810), [1505.05861](https://arxiv.org/abs/1505.05861) bulk superamplitude and nonrenormalization techniques constrain protected structures, not the entire mixed D3 non-MUV amplitude.
* [0907.2211](https://arxiv.org/pdf/0907.2211) explicit massless 2-open/2-closed tree disk integrals, reviewed with source in D364; useful perturbative disk normalization but not a massless four-open plus anti-top pair across D-instanton boundary sectors. The generic disk integral method of mapping closed operators to doubled open insertions cannot simply bypass instanton collective coordinates, boundary-changing operators, RR scalar cocycles or common contact subtraction.
* [2612.31208](https://arxiv.org/abs/2612.31208) recent D3 disk amplitudes with at most four total fields do not provide the required six-point instanton amplitude.

This list is a survey, not an exhaustive priority determination. No explicit complete physical charge-one D(-1)/D3 4-open + 2 anti-top calculation was identified.

## Local overlap and practical route

Searched tools/related.py under “double soft”, “soft dilaton”, “modular covariant derivative”; the first matched ambient tilt KK conditional R927, the others returned no closer hit. Read D356/TWO-WAVE (spin-two closed pair and graded hard polynomial conditions, not anti-top), D346/COVARIANT (pole model and RNS bridge without full BV contact), D310/SOFT (explicit linear SUSY D-term for arbitrary scalar multiplicity), D364/SOFT-HESSIAN and CUTS (canonical local filter, finite canceled denominators), and live D363 CHIRAL/AUDIT-CHIRAL (uncompactified higher-point on-shell Ward matching, finite winding forest, not the direct D3 double-scalar source calculation). This is not a duplicate of D363 UV calculation.

The feasible first calculation is the same anti-chiral simultaneous soft pair in the D3 bulk scalar sigma model plus Maxwell/D3 couplings: compute all external-leg emissions/LSZ, the direct quadratic source, and bulk cubic scalar sewing, with generic projected momenta before soft expansion. This checks transport and finite canceled propagators. Then identify the coefficient of the genuine internal four-photon instanton source with two opposite-chiral insertions after those universal pieces are subtracted. If all source-dependent local terms in a common physical subtraction are background derivatives of the same matched coefficient, the exact covariant Hessian gives the desired filter. This final identification is not established by the literature alone. Higher-derivative brane interactions, bulk normal momenta, collective-coordinate backreaction, and finite SFT terms may spoil simple application of a common-dimensional geometric soft theorem. Do not replace those missing steps with protected bulk relations.
