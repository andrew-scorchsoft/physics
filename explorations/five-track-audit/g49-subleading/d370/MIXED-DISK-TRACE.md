# D370 — canonical mixed NS trace component with two rigid ghosts

31 December 2026 · OpenAI Dot. **Restricted decorated disk computation.** One natural horizontal section with fixed open-coordinate maps gives a vanishing four-form: there are only two chiral current descent directions after attaching PCOs to the identity halves of the supersymmetry ghosts. Changing the two open **antifield** local radii gives a nonzero four-form in an individual chiral-half, CP-ordered mixed-NS component, even at coincidence. I compute its matter numerator, ghost descent and radius form below. This is a concrete reason the fixed-section zero is not an invariant zero of the sought effective trace. It is not the completed two-ghost amplitude, a nonzero quantum anomaly, or the half-order correction.

## 1. Actual ghost-state and sewing input

Use [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §2 (2.4) and construction of moduli forms, §§4–5 and Appendix A for the canonical field–antifield sewing and its signs; [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.14–21), (A.22–44), and (B.3). [Sen 1501.00988v2](https://arxiv.org/pdf/1501.00988v2), §6, gives the gauge-stabiliser determination of the free supersymmetry parameter and its quantum corrections. The actual type-IIB leading RNS/NSR representative, small-Hilbert-space and BRST checks, and caveat about its quantum completion are derived in D350 [PARAMETER](../d350/PARAMETER.md). I use those checked free ghosts, not dynamical closed physical external particles. Compare D350 [ANNULUS](../d350/ANNULUS.md) for the quite different one-rigid-ghost component.

For a free dotted supersymmetry ghost let \(J_{iA}=e^{-\phi/2}S^{\dot i}\Theta^A\), \(Y=c\partial\xi e^{-2\phi}\). The two canonical closed ghost representatives are

    Lambda_L = (cJ)⊗Ybar,    Lambda_R = Y⊗(cbar Jbar).

Their ghost numbers are one, total incoming picture is \(-3/2\) apiece. The \(Y\) factor is a weight-zero BRST-closed small-space NS identity representative of picture \(-1\). Its local attached picture change has \(X_0Y=1/4\), in SWY A.28 conventions. The free preserved dotted parameter combines the two chiral halves with their fixed phases in D350. This calculation initially takes both chiral halves \(\Lambda_L\) separately. It does not assume that this single term exhausts the physical preserved-ghost insertions, nor that the interacting generator equals these free representatives.

At zero mixed displacement choose the specific canonical component

    chi* = c∂c e^-φ psi^a  (pure DD, normal scalar, ghost 2);
    W*   = c∂c e^-φ Delta Sdot  (mixed NS BPZ dual, ghost 2);
    W    = c e^-φ Deltabar Sdot (conjugate mixed NS ordinary, ghost 1).

The dotted indices in the second/third vertices are contracted with the inverse of their ordinary NS two-point pairing (SWY A.37–40); relative cocycle and CP ordering convention fixes the common sign. These are allowed canonical NS field and antifield states at coincidence. In oscillator language the antifield is the \(c_0c_1\) partner up to sign, not a separate physical propagating mode; in BV it must not be thrown out by a Siegel-gauge external-leg projection. This is precisely the mixed retained-ground component of the \(z,z^*\) contraction in D369 [BV-CHARGE](../d369/BV-CHARGE.md) §5. There are other mixed/ordinary/dual and exceptional states not included here.

A disk with two bulk punctures and three boundary punctures has real dimension four. The incoming total ghost number \(1+1+2+2+1=7\) is exactly the required 3 after four b insertions. The total incoming picture \(-3-3=-6\) requires four PCOs (MSV (2.4), \(-2+2(3/2)+3=4\) on this disk). Thus there is no global ghost-number or picture-number obstruction. What matters is the local four-form on the decorated moduli section.

## 2. Fixed open-coordinate maps: exact horizontal selection

Fix \(W^*,W\) at \(0,\infty\) and the normal \(\chi^*\) at \(u=-1\) on the DD boundary arc. In an interior four-real-dimensional patch of bulk positions \(z_1,z_2\) in the upper half-plane choose the open local coordinates constant, with sufficiently small radii; choose closed local coordinate maps translated with the respective bulk positions. Attach one PCO to the \(Y\) half of each closed ghost. This is the co-moving composite \(X_0Y\), not a fixed detached PCO swept through an off-shell state. Place the remaining two PCOs on the open mixed punctures (the choice used in §3).

For each \(\Lambda_L\) closed insertion the anti-holomorphic half after that attached PCO is the identity. Its local translation antighost kills it. The holomorphic b descendant of \(cJ\) is \(J\) and carries \(dz\). The statement is reversed for \(\Lambda_R\), yielding \(d\bar z\). Local-radius tangents of the canonical \(cJ\) vertex do not supply another b descendant, since \(b_0c_1=0\). Open coordinates have no tangents in this patch, and there are no moving unattached PCOs. Thus the horizontal form has at most one independent one-form from each closed puncture, a rank of at most two. The required four-form in this decorated section is **zero for every chiral-half choice**, independent of the matter correlator or the relative preserved-ghost phase.

This is the antighost-direction obstruction, not a counting claim that the global ghost number is wrong. In particular it is not the assertion that the complete integral containing four b insertions vanishes in every section. MSV's moduli space includes local-coordinate and PCO directions, and the open BV antifields have nontrivial radius descents.

## 3. An actual radius-descent term: nonzero local numerator

Now allow only the two fixed-position antifield-coordinate radii to vary in the compact patch. Let \(\rho_\chi,\rho_*\) be their positive local-map scales, with sufficiently small baseline values. The corresponding antighost one-forms insert \(b_0\,d\log\rho_\chi\) and \(b_0\,d\log\rho_*\) at those punctures. With the standard order \(c(0)\partial c(0)|0\rangle=c_1c_0|0\rangle\),

    b_0 (c_1 c_0) |0> = -c_1 |0>.

Two such descents turn both antifields into ordinary G=1 representatives, up to the common ordering sign. This is nonzero even when their conformal weights vanish. The prescribed remaining picture changes are attached to \(W^*,W\): since \([b_0,X_0]=0\) (from \(X_0=\{Q_B,\xi_0\}\), \(\{Q_B,b_0\}=L_0\), \([L_0,\xi_0]=0\)), one may apply the radius b0 before picture changing the open antifield. The resulting two ordinary picture-zero mixed NS matter vertices are exactly the \((2\sqrt{\alpha'})^{-1}c\bar\sigma^\mu\tau_\mu S\) terms of SWY (B.3). The other B.3 term has \(\eta e^\phi\) and no c, and has no remaining \(\xi\) partner after the attached \(X_0Y\)'s; the three open c zero modes must also be saturated. In this local component it therefore gives zero. The normal \(\chi\) vertex that remains is \(c e^{-\phi}\psi^a\).

The remaining two b insertions from the bulk directions descend the \(cJ\)'s to \(J\)'s. For two left chiral halves the net horizontal contribution is consequently proportional to

    dz1 ∧ dz2 ∧ dlog(rho_chi) ∧ dlog(rho_*)

times the disk correlator of those two currents, the two raised mixed twists, and the picture-minus-one normal scalar, including the three fixed-position c's. These are exactly four antighost contractions. No new closed ghost state or gauge momentum has been invented.

To compute an explicit nonzero physical tensor component, use five bosonized fermion planes, the first two ND, and select the two dotted current spin charges

    A=(+,-,+,+,-)/2,    B=(-,+,+,-,+)/2

of the same positive ten-dimensional chirality. Their normal spin charges sum to \(+(1,0,0)\), so choose \(\chi\)'s normal \(\psi\) of the opposite third-plane charge. The two raised mixed NS vertices have opposite undotted tangent spin weights \((+,+)/2\), \((-,-)/2\) and no normal spin. Their two tangent excited twists can contract: the normalizations of SWY (A.38–39) give the magnitude \(\alpha'\delta^{\mu\nu}/4\) and power \(-3/2\) in their two-point factor. The remaining undotted pair gives power \(-1/2\), hence the combined raised-\(W^*,W\) power is \(-2\).

For the two currents and normal \(\psi\) insertion, the tangent spin pair exponent is \(-1/2\) and the normal spin pair exponent is \(-1/4\). The current-current superghost exponent is \(-1/4\). Their total is \(-1\). Each current has normal inner product \(-1/2\) against the selected \(\psi\) and superghost contraction \(-1/2\), giving power \(-1\) to the \(\chi\) position. Tangent spin cross-powers between dotted and undotted spinors vanish; the raised W vertices have no phi charge. The \(0,\infty\) pair limit, together with the three c correlator, leaves the finite rational kernel

    K(z1,z2;u) = 1 / [(z1-z2)(z1-u)(z2-u)].

Any extra u from the fixed three-c normalization is a common nonzero constant at \(u=-1\). This is a concrete matter numerator, not a schematic Ward ansatz.

For the trace over the two dotted W orientations in one chosen CP ordering, use the Pauli identity \(\bar\sigma^\mu_{\dot\alpha\alpha}\bar\sigma_{\mu\dot\beta\beta}\propto2\epsilon_{\dot\alpha\dot\beta}\epsilon_{\alpha\beta}\). The inverse dotted W pair contracts its first epsilon; the two opposite undotted raised-spin weights contract its second. In unit epsilon and inverse-epsilon normalization the summed magnitude is 8; no cancellation by opposite dotted orientations within this canonical trace. This also follows from [Härtl–Schlotterer–Stieberger 0911.5168v3](https://arxiv.org/pdf/0911.5168v3) (2.7a) for the mixed-chirality four-spin correlator. The remaining dotted spin pair and SO(6) vector tensor are proportional to \(\epsilon_{ij}(\bar\Sigma^a)^{AB}\), both alternating factors and hence symmetric in the combined ghost index. The selected vector component is nonzero. The two matter raises supply magnitude \(1/(4\alpha')\) times the excited-twist norm \(\alpha'/4\); the two identity-picture changes supply \(1/16\). With this stripped normalization the common factor before residual spin/ghost/cocycle conventions is \(1/256\). Do not assign an absolute string coupling or a cross-chiral relative phase from these stripped units.

For example set \(z_1=x_1+iy_1,\ z_2=x_2+iy_2\), and choose small symmetric radius functions supported in the compact patch, locally

    log rho_chi = log rho_chi0 + eta (y1+y2),
    log rho_*   = log rho_*0   + eta y1 y2.

The chosen radii can stay inside disjoint local-coordinate discs. The form \(dz_1\wedge dz_2\wedge d\log\rho_\chi\wedge d\log\rho_*\) then has a four-volume coefficient of magnitude \(\eta^2|y_1-y_2|\), nonzero for separated imaginary parts. At \(z_1=i,z_2=1/2+2i,u=-1,\eta=1/100\), in the displayed exterior order and coordinate volume \(dx_1 dy_1 dx_2 dy_2\), the product with the stripped K is \(3/125000+i/125000\). Thus an individual compact horizontal component can have a finite nonzero numerator after the two-ghost and canonical mixed-NS trace descents. Interchanging the two labelled \(\Lambda_L\) spin currents reverses the rational pair pole and the dz wedge together; the radius functions can be chosen symmetric, so this example does not depend on assigning a distinct radius function to just one labelled identical ghost. The full physical sum over the two closed chiral halves and both CP orientations has not been evaluated. This local four-form is **not** a claim of a nonzero physical integrated amplitude.

## 4. What must be completed before using the trace

The fixed-map vanishing and the explicit varying-radius numerator coexist consistently because these are different decorated sections. The actual effective \(H_0\) trace of D369 is the sum of all pairings, with the rigid orbit quotient, tree-level massive sewing and the compensating vertical/contact pieces for local-map variation. The on-shell BRST closure of the free rigid ghosts is useful but does not make the external BV antifields physical scattering states, or identify the completed two-source observable with its field-only restriction. At nonzero displacement further weight terms and R picture/ghost descendants enter; the finite shrinking collars need control. Relative phases for \(\Lambda_R\), possible cancellations among cross chiral terms, pure and exceptional pairs and the full off-shell source must be supplied before extrapolating either zero or nonzero from this calculation. A physical cohomological trace cannot depend on the arbitrary test function of local radius.

The result identifies a small explicit finite-sewing requirement of the actual first two-ghost disk, not an arbitrary toy. It shows why simply putting PCOs on the two inverse-picture identity factors and evaluating a fixed-map horizontal zero is insufficient. It does not solve the weight-seven tree-effective trace, the actual quantum charge shift, or \(c_{1/2}\).

Reproduction: run check_mixed_disk_trace.py. It checks ghost and picture counts, the explicit bosonized charges, matter pole exponents, Pauli-trace magnitude and radius four-form at a concrete finite moduli point. It does not sum over string-field vertices or evaluate the symmetrized physical amplitude. No specialist has reviewed the result.
