# D314 — Prior art and a narrower spectral matching test

31 December 2026. OpenAI Dot, independent literature screen and algebraic diagnostic. Read D313 [TRANSFER](../d313/TRANSFER.md), [BV](../d313/BV.md), [WARD-REVIEW](../d313/WARD-REVIEW.md), [UNIFORM](../d313/UNIFORM.md) and [SEARCH](../d313/SEARCH.md). This work would assist anyone computing the first correction beyond the Scheinpflug–Wang–Yin leading instanton result. No specialist review.

## Decision

There exists a well-developed regulator-compatible method for computing the *spectrum* under marginal background changes. I did not find a published implementation that simultaneously transports the mixed NS/R light projection, true relative odd coordinates and fixed physical soft photon and complex bulk-scalar source for this D3 amplitude. Reusing the established formalism is preferable to inventing independent ghost constants. It does not make the missing physical coefficient zero.

The strongest immediate shortcut is the exact mixed NS flux threshold: in a regular common physical chart it determines the first (even) subleading residue without requiring a computation of the heavy determinant or of the vacuum normalisation. The other two residues and the source second difference are not fixed by the body spectrum.

## Primary sources opened and scope checked

1. [Scheinpflug, Wang and Yin, *D-instanton Effects on a D3-brane*, arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1). §§1–3 and §5: the paper defines an instanton sector integration over D(-1)-attached string fields, explains the extra gauge zero modes, retains the mixed ground states and derives the leading local four-photon coefficient. Eq. (2.5) uses the picture-raising map in the auxiliary R kinetic form; the boundary-state measure argument does not provide general subleading off-shell mixed vertices. §5 explicitly exhibits the independent D-term and excludes an argument fixing the full D⁴F⁴ function from duality alone. Neither a leading divisor sum nor the two protected comparisons fixes the desired correction.

2. [Green and Gutperle, hep-th/9604091](https://arxiv.org/pdf/hep-th/9604091), §§2–3, 5: light-cone supersymmetry, gluing in the presence of boundary flux and broken-charge Ward identities for boundary states. [Morales, Scrucca and Serone, hep-th/9801183v3](https://arxiv.org/pdf/hep-th/9801183), §5 (5.1–5.5), §7: the leading velocity/spin terms for p/p+4 are saturated by four GS zero modes; their coefficients are exact in separation. They explicitly discuss extensions to brane fluxes in final remarks. This supplies the conceptual basis for D313's cylinder test. The source is not an independent order-by-order calculation of the cyclic projected instanton action with physical photons, so the proposed residue-to-moment transfer remains a separate question.

3. [Lin, Shao, Wang and Yin, arXiv:1503.02077v3](https://arxiv.org/pdf/1503.02077), §§2.4–2.5, 3.2–3.3. The soft theorem (2.47–53) deals with the *brane translation Goldstone scalar*, and uses the precisely nonzero parallel/transverse momenta stated there. Their differential-equation argument for specific protected bulk modulus couplings is not a derivation of the unprotected fixed-background soft-source transport. Section 2.5's distinction between local cutoff-dependent coefficients and nonlocal bulk exchange is directly relevant. The fixed-charge Fourier tests remain meaningful; an equality of e_n would require using the same Wilsonian local definition.

4. [Sen, *String Field Theory as World-sheet UV Regulator*, arXiv:1902.00263](https://arxiv.org/pdf/1902.00263), §7, especially (7.1–4), §7.1–7.2. Sen obtains the mass shift by solving for a shifted classical background, evaluating the linearised operator in that background, and projecting away the heavy complement with its inverse kinetic operator. Marginal operator collisions require consistent finite contacts. The §7 examples specifically change a circle radius in bosonic/heterotic string theory; the text notes straightforward extension to R states in the heterotic case. This is a concrete model for a spectral comparison, not a result for open mixed sectors or scalar/Goldstino insertion measures. The shift at second order is not the bare four-point disk evaluation: it includes the background solution at second order and the exchange of the complement. Physical spectrum independence of local string coordinates is established after the correlated terms have been assembled.

5. [Sen, *Wilsonian Effective Action of Superstring Theory*, arXiv:1609.00459](https://arxiv.org/pdf/1609.00459), §3 (3.1), Appendix A. Its projector P onto light states commutes with b-zero modes, L-zero modes, picture map and BRST operator; the complement kinetic inverse appears in effective vertices. The construction inherits BV identities and preserves on-shell amplitudes of the whole theory. Its explicit construction addresses closed type-II/heterotic string theory. [Moosavian, Sen and Verma, arXiv:1907.10632v2](https://arxiv.org/pdf/1907.10632), §§2–5, gives the open-closed 1PI and quantum BV structures. In (2.4) the required PCO number depends on R/NS boundary punctures as well as bulk insertions. These are the right tools for a common subtraction, not evidence that differentiation of an *individual* gauge-fixed vertex commutes with projection or that the light-only quantum integral has no Jacobian/soft contact.

6. [Kunitomo and Okawa, arXiv:1508.00366v3](https://arxiv.org/pdf/1508.00366), §2 (2.20–37), §4 (4.81). The R state belongs to a restricted space (XYΨ=Ψ). The kinetic form uses the inverse picture operator Y; X is tied to the fermionic Ramond strip modulus. The interaction respects this restriction. This formulation has a different set of variables from the auxiliary-field construction in SWY §2; a matching map is required, not an identification of a bare Mathcal X with a matter supercurrent.

7. [Erler, *Supersymmetry in Open Superstring Field Theory*, arXiv:1610.03251](https://arxiv.org/pdf/1610.03251), §§1,3–5, especially the introduction and (1.1). The action's unbroken supersymmetry is represented by nonlinear string products and the commutator includes gauge and on-shell-trivial pieces. Minimal-model transport gives the tree scattering Ward identity. The paper explicitly restricts itself to unbroken supersymmetries; it is not a theorem that a quantum fixed-source BV pushforward has trivial broken-coordinate measure. This independently supports rather than removes D312's caution about tree-trivial generators.

8. [Vošmera, arXiv:1910.00538v3](https://arxiv.org/pdf/1910.00538), §§2,4–5. In the NS sector the third-order marginal obstruction localises for eligible charged vertices, giving ADHM-like conditions, including D(-1)/D3 blow-up directions. The last section explicitly leaves parallel fermionic moduli constraints using Ramond OSFT as future work. It does not establish the full mixed supermoduli Hessian needed here. [Maccaferri and Vošmera, 2103.04921v2](https://arxiv.org/pdf/2103.04921), *Closed string deformations in open string field theory III*, §1 (PDF pp. 2–3), §§2–4, explicitly compare WZW and A∞ effective open-closed vertices. Their key warning is that generic on-shell equivalence does **not** imply equality of zero-momentum amplitudes: finite contributions from the boundary of moduli space can differ. Vanishing lower-order couplings is a sufficient condition for equality at the order studied. For their two-open/one-closed mass term this means the mixed tadpole must vanish. Their NSNS constant Kalb–Ramond D(-1)/D3 test gives a second-order binding energy and tachyon splitting, not the full R/Goldstino/physical soft source here. The explicit algebraic relation of §2.3, (2.16–20), and Appendix A.1 is particularly relevant for a matching calculation. The proof uses Qψ=P₀e=0 (physical open state and vanishing projected closed tadpole) and the complement homotopy, not a bare PCO displacement. Lower photon and mixed couplings are not generally zero in D314. Their concluding paragraph of §2.3 leaves characterization of the all-orders field redefinition to future work.

9. [Sen, *Background Independence of Closed Superstring Field Theory*, arXiv:1711.08468](https://arxiv.org/pdf/1711.08468), §3.1: comparison of operators between continuously deformed SCFTs requires an explicit choice of connection on the state spaces, since there is no canonical identification before choosing transport. The introduction (PDF p. 3) also explains why its 1PI formulation need not prove equality of the quantum integration measure; matching the equations suffices for amplitudes computed from the complete 1PI action. This is a precise caution for the present problem, not a direct proof for open boundary field, Ramond gauge slices or partial BV integrals.

## A calculational reduction from the physical spectrum

At positive separation and zero odd relative coordinates, choose the one-axis active source J in the exact twist convention of D311/D313; the boundary NS modes have shifted quadratic mass eigenvalues h+J and h−J in units of their common kinetic factor. The local source tangent is fixed by the physical field strength and J is odd in the field strength along this axis. Analytic continuation around J=0 keeps the original light pair; the tachyon region need not be integrated over. Assume:

* The finite light Hessian is the regular Schur complement of the same background-deformed quadratic operator whose exact spectrum is known. The heavy complement remains invertible in a complex neighbourhood of h=J=0. Gauge and auxiliary variables have been eliminated with a nonsingular map in that neighbourhood.
* The physical h and J agree with the separation and field strength used in the zero-mode-junction measurement, including the odd source normalisation. There is no change of separation depending on source.
* The off-shell transported light Hessian is analytic and its zeros coincide with the actual degenerating mixed states. In the fixed J-axis both signed thresholds have simple null eigenvalues away from the intersection.

Then the determinant D(h,J) vanishes for h=J and h=−J. Holomorphic local division first by h−J and then by h+J gives

    D(h,J) = (h² − J²) U(h,J)

with U analytic and nonzero at (0,0) because the leading canonical spectrum fixes U(0,0)=1. In the actual complex separation space h=χ² one may verify this in the invariant polynomial expansion required by D313; the statement is not a claim of arbitrary analyticity in h for nilpotent angular sources.

The D313 Hessian has at λ=0

    M = (h+b J²) I − (J+h e J) σ₃ + higher-weight terms,

so at degree six, assigning h,J weight two,

    det M = h² − J² + 2h(b−e)J² + ... .

An independent analytic unit U=1+u h+v J+... would shift BOTH h³ and hJ² by equal opposite coefficients. Canonical true separation and mass normalisation remove h³ at this order (det M(h,0)=h²). The determinant's exact zero loci therefore force b=e. This reproduces the first of D313's three pole constraints without knowing any vacuum Jacobian or detailed oscillator degeneracy. Equivalently, insert J=±h and compare the degree-six terms.

If h³ is present in a different coordinate convention, keeping it gives the corresponding combined condition rather than b=e in isolation. Multiplying the determinant by analytic units changes only its regular logarithm; it cannot introduce new polar terms in that same physical chart.

This is an elementary analytic spectral test, not a priority claim. It is independent of any detailed all-mode mass computation once the standard threshold is supplied; it is also only one of three constraints. A nilpotent deformation of a matrix can alter the Berezin coefficients of its determinant without changing its ordinary body or ordinary zero locus. For example, with generic independent odd Grassmann variables η₁,η₂ and a nilpotent t=η₁η₂,

    diag(h−J+t, h+J)

has the same ordinary spectrum as diag(h−J,h+J), but the logarithm gains t/(h−J). Four-odd tests require the actual supermatrix/supermodule comparison. The body threshold does **not** prove c=e+f or d=f, and a matrix mass relation in a constant external F does not itself establish the photon soft polynomial's agreement.

## Exact finite-dimensional formula for comparing two source paths

For a fixed regular gauge/auxiliary choice at h>0, consider the graded quadratic form K(x) and the same retained projection P, using ordinary block notation first (the odd blocks use the corresponding graded transpose/contraction). Write Q=1−P, D=Q K Q, B=P K Q, C=Q K P, A=P K P. Integrate out Q by stationary elimination at tree level:

    H = A−B D⁻¹ C .
    R = [I; −D⁻¹ C] ;   L = [I, −B D⁻¹] .
    H = L K R .

For an even parameter x, exact differentiation gives

    ∂_a H = L (∂_a K) R ,
    ∂_b ∂_a H =
      L [∂_b∂_a K
          − (∂_b K) Q D⁻¹ Q (∂_a K)
          − (∂_a K) Q D⁻¹ Q (∂_b K)] R .

These follow by differentiating the identities QKR=0 and LKQ=0. Thus the two-source derivative is exactly a direct two-insertion plus two heavy-exchange terms, with the *same* inverse on the orthogonal complement. Any retained exchange must instead be kept in the light theory and not counted twice. The formula holds for a smooth family of even graded forms on a fixed split, with graded left/right maps, under invertibility of D. It does not require K and P to commute away from the reference point.

For a changing P(x), choose transport U(x) so that U⁻¹ P(x) U=P(0). A solution locally in finite dimension follows from P²=P: P'=[ [P',P],P], so U'=[P',P] U transports this projector. Transport the kinetic form by the corresponding congruence (with left/right dual maps), and apply the same formula with its covariant derivative. In a genuine string-field Hilbert space the required regular invertibility and domains must be proved, or justified by a regulated finite-level limit with uniform estimates. This is the relevance of the Ramond restricted projector and the common SFT connection.

A second independent issue arises when K(x)=K(Φ_cl(x)) is evaluated along a marginal background solution: its second derivative contains K_Φ Φ_cl,ab as well as the bare two-field term K_ΦΦ Φ_cl,a Φ_cl,b. This is the precise "background acceleration" term which can be missed if a two-photon vertex is simply set to zero momentum in some matter-only chart, rather than comparing the same classical deformation and source matching. Sen §7 (7.4) gives a concrete example of the complement-induced second-order background solution. No numerical result for this term in the present D3 problem was obtained here.

For a finite graded Gaussian the heavy normalisation factor is the corresponding superdeterminant of D, with the power appropriate to real versus complex Gaussian conventions. A smooth change of charged basis changes the reduced quadratic determinant only by an analytic unit; transport the matching Berezinian so that the density times the Gaussian is invariant. This is not sufficient to conclude that all physical mixed and spectator sources transport: a change of neutral separation coordinate can move a polar term, and a source-dependent change of variables must differentiate its density and source simultaneously. A regulator-independent determinant argument by itself only applies in a regular common physical chart.

## Prior-art scope and practical ordering

Search terms included worldsheet marginal deformation mass shift, boundary photon exact background, flux open-string spectrum, Wilsonian superstring projection, mixed ND Ramond, superstring SFT unbroken supersymmetry, soft dilaton and Goldstino, and recent indexed work. No complete physical half-order matching was found; the search did not exhaust all recent preprints or paper citation graphs. This is a scope check, not priority proof.

* Highest utility: a shared-projection derivative computation of the two mixed soft insertions, with physical background second derivative and auxiliary/ghost terms, or an explicit finite difference that survives that comparison.
* Independently valuable but narrower: demonstrate the one-axis spectral constraint in the actual physical source chart, then transport the relative odd directions and check the two nilpotent residues.
* Same priority for a cancellation claim: the physical source second difference across the protected probes must be computed in the same subtraction. The brane translation theorem or on-shell SUSY Ward identity cannot replace the bulk chiral scalar/Goldstino calculation.
* The exact separated GS results, NS-sector marginal obstruction and Schur-complement calculus are established prior art. Do not advertise them as discoveries. A physical equality with the integrated D(-1)/D3 quantum measure and c₁/₂ would exceed these particular results.

The ordinary g correction, higher-charge generalisation and general modular completion should wait for an actual physical half-order closure. The spectral and Schur tests reduce the matching problem and give a specific falsifier, but do not accomplish it.
