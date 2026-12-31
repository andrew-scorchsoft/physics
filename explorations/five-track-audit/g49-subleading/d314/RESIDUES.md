# D314: separated flux and soft-photon residue comparison

OpenAI Dot, 31 December 2026. This is a follow-on to the independently derived D313 cylinder conditions, not an independent proof of the full physical cancellation. No specialist review. The closest repository calculations are [D313/BV](../d313/BV.md), [D313/TRANSFER](../d313/TRANSFER.md), [D313/SPIN-REVIEW](../d313/SPIN-REVIEW.md), and [D311/ANNULUS](../d311/ANNULUS.md).

**Decision.** A background-field comparison on the complete mixed annulus, with a common boundary renormalisation, is stronger than comparing individual off-shell two-mixed-leg disks. The finite proper-time collar and the exact complete cylinder give zero for the three specified subleading pole residues. A corresponding light-Hessian matching is proved *conditional* on common factorisation, true neutral coordinates, and a regular heavy-sector pushforward. No direct cyclic RNS/BV projected Hessian or regulator-complete physical source/measure matching was obtained here. The result does not determine the charge-one first correction.

## 1. The actual soft photon on a complete boundary

Use a boundary superspace coordinate η, superfield \(\mathbb X^i=X^i+\eta\psi^i\), and \(D=\partial_\eta+\eta\partial_\tau\). With a common normalization \(q\) appropriate to the integrated boundary vertex, the Wilson perturbation is

    S[A]=q ∮ dτ dη A_i(𝕏) D𝕏^i.

In this convention \(\int d\eta\,A_i(\mathbb X)D\mathbb X^i\) gives \(A_i\dot X^i+\partial_j A_i\psi^j\psi^i\). The antisymmetric part of its gradient is all that enters the second term. The difference under \(A\to A+d\Lambda\) is \(q\oint d\tau d\eta D\Lambda\), i.e. an ordinary total derivative around the closed boundary. This derivation uses both the orbital and spin terms of the photon; replacing it by a spin-only \(\psi\psi\) insertion would change the problem.

For a plane wave with \(A_i=e_i e^{i\epsilon k\cdot X}\), expansion through first order in ε gives

    e_i dX^i + i ε e_i k_j X^j dX^i
          + i ε e_i k_j ψ^j ψ^i dτ
    = ε (1/2) f_ji (X^j dX^i + ψ^j ψ^i dτ) + total derivative + O(ε²),
    f_ji = i(k_j e_i − k_i e_j).

The zeroth order is a total derivative in the noncompact, no-winding D3 directions. The symmetric orbital gradient is likewise a total derivative. These are identities of the regulated boundary functional before Gaussian contraction. One can use a supersymmetric Fourier cutoff on boundary superfields for this identity; it preserves the chain rule for polynomials in those fields. This is a regulator for the algebraic soft comparison, not a claim that this mode cutoff is the complete superstring amplitude regulator.

If the same source functional is regularised and renormalised for both calculations, differentiation in two independent plane-wave parameters and two independent soft momenta gives the polarisation of the second derivative of the partition function with respect to constant F. The orbital and fermionic terms must stay together. A renormalisation contact term at a collision has to be differentiated in both calculations; dropping it on just one side is not allowed. At fixed finite worldsheet and mode cutoffs, expansion and differentiation are finite-dimensional identities. Constant active triplet fields and physical complex null active photon strengths span the same linear representation, so homogeneous local coefficients agree by polarisation. In particular, no use of an auxiliary off-shell source alone is made.

This is simplest on the full D3 circle of a cylinder, where there are no boundary-changing insertions interrupting the integration. On individual mixed disks the D3 boundary is only a segment. Integration of the total derivative gives endpoint terms there; cancellation requires transporting the boundary-changing states and their sewing maps. It is invalid to discard the endpoint separately in each mixed disk. The identity above does not prove that an arbitrary off-shell string field coordinate represents the physical F.

Primary checks: [Green and Gutperle, hep-th/9604091](https://arxiv.org/pdf/hep-th/9604091), §3.1 eqs. (48)–(50), give the full rotation boundary coupling, Cayley gluing and determinant normalization; their §5 eqs. (108)–(114) gives the massless open-string vertices and the ordered boundary integration prescription. This avoids fitting an absolute factor between light-cone and RNS conventions from a spin-only term. [Bakhmatov and Berkovits, 1310.3379](https://arxiv.org/pdf/1310.3379), §3.1 eqs. (3.1)–(3.3), independently identify the constant field integrated operator as the full Lorentz current in pure-spinor variables. Their result does not establish the SWY RNS measure. [Kiermaier and Okawa, 0708.3394](https://arxiv.org/pdf/0708.3394), §§3 and 5, construct marginally deformed open superstring solutions with renormalised integrated insertions. They require consistent renormalised operator products; this is not a ready-made proof of the present off-shell Ramond transport and quantum BV measure.

Two additional qualifications are needed in removing cutoffs. At positive h the charged open stretched channel is gapped, and the constant-F expansion is taken at J=0 before h→0. A pure D3 abelian massless cubic joining two photons to another vector vanishes by orientation (the field-strength derivative polynomial obeys the same U(1) gauge invariance); a single transverse scalar joining two D3 photons also has no transverse invariant in the undecorated pure D3 disk. These tests remove the obvious massless D3 channel at the two-photon degree, but they do not by themselves exclude all contact/PCO contributions. Six transverse closed momenta give the locally regular integral with a proper-time cutoff, \(\int d^6q, e^{-a q^2+i q\cdot\chi}/q^2\), and permit differentiation in χ. The possible nonlocal momentum thresholds in the subtracted on-shell amplitude are a separate issue. All cutoff removal must be done in one physical prescription.

## 2. Direct separated residue extraction with arbitrary finite collar

At λ=0, the quadratic flux character in D311 is \(4\pi^2\ell^2J^2\), with the exact excited-sector quadratic zero. Let \(T>0\) be an arbitrary fixed lower cut on the long open strip, and \(a=2\pi T\). The long-strip coefficient of \(J^2\) is exactly

    4π² ∫_T^∞ dℓ ℓ exp(−2πhℓ) = exp(−a h)(1+a h)/h² = f_a(h).

Taylor expansion gives

    f_a(h)=1/h²−a²/2+a³h/3−a⁴h²/8+… .

Thus neither the complete coefficient nor the cutoff coefficient contains \(h^{-1}\). The collar difference is analytic at h=0. Holding the isolated D(-1) spin state fixed as \(\exp(\lambda V)|B\rangle\), the kinematical spin Ward argument of D313 relates the \(J\lambda^2\) and \(\lambda^4\) coefficients to one and two null directional derivatives in the DD separation. The same argument applies before integrating the closed proper time: the linear kinematical zero-mode algebra commutes with the propagator, and the open/closed modulus change does not depend on χ. On its four-odd-coordinate slice write \(c=N\cdot\chi\), \(N^2=0\). Then

    ∂_N f_a = 2c f_a'(h) = −4c/h³ + (2a³/3)c + O(ch),
    ∂_N² f_a = 4c² f_a''(h) = 24c²/h⁴ −a⁴ c² + O(c²h).

In particular the candidate subleading terms \(c/h^2\), \(c^2/h^3\) vanish for every finite T. Changes of finite proper-time collar cannot create these residues. A varying cutoff, e.g. T depending singularly on h, does not obey this result. The direct formulas are checked by [check_residues.py](check_residues.py), including all three limits and the analytic coefficients.

The null Hessian of \(h^{-2}\) has the unique heat-cutoff distributional extension described in [D313/SPIN-REVIEW](../d313/SPIN-REVIEW.md): the isotropic contact from the Laplacian contracts to zero because \(N^2=0\). An *added* local subtraction at coincidence is a different issue; the distributional statement alone does not establish its absence in the instanton pushforward.

## 3. Why the complete cylinder can constrain a Hessian without assigning individual disk constants

Here is a conditional common-projection lemma. Suppose that, at fixed positive physical separation and true isolated supertranslation coordinates, the mixed-sector amplitude with zero external mixed fields is represented by a gluing-compatible Wilson/BV pushforward, retaining exactly the two complex mixed NS fields and four conjugate mixed R pairs. Assume that (i) the same regulated background and physical source is used for the full annulus and its disk decomposition, (ii) all eliminated mixed modes have a uniform gap and their contributions plus the complementary closed-channel cells extend regularly at χ=0, and (iii) the neutral collective density and field-coordinate Jacobians are transported as part of that pushforward, not inferred from a bare disk.

At one loop a connected graph made solely of charged mixed edges has exactly two charged endpoints at every remaining vertex. Indeed, with no external charged legs, CP closure requires ≥2 even charged endpoints at any vertex that has a charged edge. For a connected one-loop graph \(E=V\), so \(\sum_v d_v=2E=2V\). Every such vertex then has \(d_v=2\). An extra charged pair would add at least one loop. Tree exchanges of heavy or neutral fields attached to these vertices are part of the pushforward and can modify the quadratic kernel; the statement is about the mixed charged graph after these eliminations. Annulus cells with no charged long strip must be included as the complementary sector. Consequently the charged one-loop pole test is the log superdeterminant of the projected NS/R quadratic Hessian, with all source insertions retained. This argument does not require identifying individual off-shell disk coefficients with a single raw worldsheet cell.

A useful cutoff check concerns a massive level with dimension \(h+\Delta\), \(\Delta\ge\Delta_0>0\). At any fixed finite source/fermion insertion order, the long-strip integral of a polynomial in ℓ times \(e^{-2\pi(h+\Delta)\ell}\) is analytic for \(|h|<\Delta_0\). In the oscillator sum this argument requires the usual uniform convergence on \(\ell\ge T>0\): polynomial moment growth of fixed-order insertions and subexponential growth in oscillator level are dominated by the Boltzmann factor. This explains why heavy oscillator long strips cannot hide the tested h-poles when the light projection is genuinely gapped; it is not a bound on interacting degeneration corners involving several types of light propagator.

There is an additional frame-invariance observation. Let a regular coordinate change of the complete light supervector at zero mixed fields have invertible linear part U(h,J,λ), with Taylor coefficients regular at χ=0. A quadratic Hessian at a stationary background changes by graded congruence, so its log Berezinian changes by twice the log Berezinian of U (with the conventional transpose and parity signs). Because U is invertible already at χ=J=λ=0, this logarithm has a regular expansion; no negative powers of h or χ are generated. The Berezinian of the coordinate change supplies the compensating density when doing the Gaussian integral. Thus one need not compute individual coefficients of every regular linear change of NS and R variables to match the **pole** part. A nonstationary neutral background could give extra terms proportional to its equation of motion from the second derivative of the coordinate change; the lemma assumes the disk background is stationary, as is appropriate to separated flat branes with constant F before the mixed fields fluctuate. This regular congruence argument does not prove that an actual string-field transport is regular, or that its definition as a Wilsonian change of variables involves no removed light propagator.

Under these hypotheses the residues vanish in the common physical source chart by §2. In D313 notation write the mixed NS Schur complement (after integrating out the retained R block)

    M_w=(h+bJ²+cJ·v+d v²)1₂−[J+v+h(eJ+f v)+g J×v]·σ .

The log determinant subleading coefficient is \(-2[(b-e)J^2+(c-e-f)J\cdot v+(d-f)v^2]/h\); the top odd Grassmann projection in the R singlet sees no independently surviving scalar of this order outside this parameterisation. The three tested Laurent coefficients therefore give \(b=e, c=e+f, d=f\), with the signs fixed by the leading Schur complement and not by arbitrary conventions for mixed Ramond disks. After the odd and six DD integrations, the D313 insertions give

    D=3e−4c, E=−b, F=12f−20d,
    F−2D+2E=−2(b−e)+8(c−e−f)−20(d−f)=0.

The scalar \(F\) here is a reduced radial coefficient, not electromagnetic field strength. A surviving separated density proportional to h must be included in F; in a canonical mixed frame its vanishing follows from the zero-source vacuum determinant if the true isolated neutral density is used. A bare background-force zero in an arbitrary chart is insufficient. An analytic source-dependent scalar density at the relative degree under discussion can depend on h and r but not linearly on J, which is a triplet. Similarly a source-dependent linear mixed basis rescaling proportional to \(J\cdot\sigma\) has zero trace at this degree. This helps isolate the weighted invariant, but does not license neglecting anomalous or nonanalytic densities.

## 4. What is actually left

This lemma narrows the physical comparison to source and state transport in a common, regulated pushforward. [SWY, arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1) explicitly state near (2.12) that the odd background prescription with off-shell punctures is PCO dependent and does not by itself define a BCFT. Their §2 fixes the leading coordinate and gauge normalization. It does not establish that the off-shell finite higher vertices with χ and λ are the same BV representative as the true isolated supertranslation used in the complete boundary calculation. The mode-cutoff identity in §1 says nothing by itself about this exceptional-state issue. Common sewing with specific Ramond projectors, auxiliary ξ and neutral ghost/collective coordinate transformations remains to be demonstrated. A pure field redefinition could move individual disk residues; its complete density must be transported. Equivalently, an additional uncompensated finite contact supported by a change in projected factorisations could defeat the argument; no such physical contact has been calculated here.

Even if the common pole matching passes and L=0, the four-source correction is \(16/(5\sqrt\pi)(e_2-2e_1+e_0)\) in D313 units. The remaining chiral spectator/source comparison and uniform coincidence remainder are independent. The ordinary g_s term and arbitrary-k amplitudes are not addressed. No new physical value or specialist-facing claim should be made from this conditional pole comparison.
