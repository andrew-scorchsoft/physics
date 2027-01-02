# Extremal two-graviton current test at charge one

2 January 2027 · independent native Dot calculation prompted by the direct curvature test in the completed Claude D390 review (PR #252, head 1c8b42a2f6b9f5e170db29f997e2d99359df6353). **Partial local result only.** No specialist review. No calculation of the full physical half-order coefficient.

## Question and scope

Can the relative \(\sqrt{g_B}\) term of the charge-one physical brane \(R^2\) amplitude be calculated without invoking the protected modular coefficient? D419/D425 and Claude D390 tie that physical correction to the photon correction under their stated local scattering assumptions. D381/GG-ABSOLUTE and GRAVITONS give the leading graviton disk and the ordinary next-momentum projection. We try to isolate the regular one-leg mixed disk with an actual extremal tangent polarization. We do **not** determine the vacuum light density or the global quantum sewing chain.

Sources:
- Scheinpflug–Wang–Yin (SWY) [2602.21281v1](https://arxiv.org/html/2602.21281v1), (2.14), (2.20)–(2.27), (3.3), (3.5)–(3.8), App. A.36–A.41 and the off-shell caveat after (2.12).
- Green–Gutperle [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011), §7, particularly (7.10)–(7.13): the pure four-\(\theta\) graviton disk obtained from the scalar response.
- Sen [2104.11109v3](https://arxiv.org/pdf/2104.11109), §6, particularly (6.22), for the single-brane physical tensor.
- Bachas–Bain–Green [hep-th/9903210](https://arxiv.org/pdf/hep-th/9903210), (2.4)–(2.8), for a nonzero two-graviton spin-two shear test.
- Repository D381/GRAVITONS and GG-ABSOLUTE (angles, leading tensor, worldsheet grading), D313/SCALAR and D348/RR-DISK and Claude D390/CONTROLS-ROUTE and REVIEW-CONTROLS (bottom scalar leg coefficient in a common coincident prescription). The bottom scalar disk value is an **input**, not rederived here.

## Extremal projection and grading

At generic nonzero tangent momentum use the continuation \(p=(i\sqrt h,0,0,0)\), \(p'=-p\), \(P^2=Q^2=h\) for the normal momentum completions. A transverse tangent traceless shear is a spin-two polarization for the tangent rest little group. Pair opposite extremal weights; the physical tensor is nonzero. The eight common exact modes transform as \(2\otimes4\). The spin-weight +2 subspace of \(\Lambda^4(2\otimes4)\) is exactly one-dimensional, \(\theta_+^1\theta_+^2\theta_+^3\theta_+^4\). Its opposite weight on the other disk saturates the eight modes. Choose the external polarization paired with that extremum, not the zero same-weight polarization. This is the little-group version of the unique spin-two map in D381. Spin-two in the bulk middle component is the graviton; the four-form cannot mix into this component. The nonzero elementary pure disk is checked in D381.

In D381's eighth-power grading, a closed leg costs 8 and a disk costs -8. Two closed legs on one disk, or the annulus with one closed leg, cost 8 relative to the leading pair of disks, beyond the target grade 4. The mixed disk with just a pair \(w,\bar w\) costs 4. A mixed Ramond pair or mixed NS/R pair costs more (3 per lifted fermion, 2 per light boson). One pure-disk lifted \(\lambda\) substitution costs 3 but a single one has zero Grassmann integral if the stretched fermions have no source: \(2n_{\bar\mu\mu}+n_{\mu\lambda}=8\) makes \(n_{\mu\lambda}\) even, and hence the unsaturated \(\lambda\) count even. Two substitutions cost 6. The pure Cartesian displacement phase produces at least two extra momentum powers after angular averaging, not an \(R^2\) half-term. A one-wave D3 conversion through a massless open line costs grade 4 but has no tangent spin-two intermediate massless state; massive contacts are part of the mixed one-leg coefficient and must not be counted twice. These facts do not exclude relative grade-4 **vacuum** measure/action corrections.

Only one mixed NS pair can occur with otherwise leading sources at this relative order. After the leading \(\lambda,\mu\) integration at zero flux, the rotational density depends on \(U=\bar w w\) alone, so its triplet average is zero. The surviving singlet can be projected onto the unique \(\theta^4\) extremum. The other disk has no \(w\)-dependent source with which to contract the triplet. This last statement is for the graded expansion, not a proof of uniformity near a degeneration.

## Explicit local exponent check

Use the free-field bosonization \(H_1,H_2\) for Spin(4) and three further \(H\)'s for Spin(6). Double all five spin charges and the bosonized superghost charge. The extremal currents
\[
j_A=e^{-\phi/2} S^+\Theta_A
\]
have doubled charge \(q_A=(1,1,s_A)\), \(g_A=-1\), with \(s_A=(+++),(+--),(-+-),(--+)\) up to an overall internal chirality flip. The opposite extremum yields the same exponents. A pair of exponentials has matter-plus-ghost exponent
\[
e(a,b)=(q_a\cdot q_b-g_ag_b)/4 .
\]
The twist \(\Delta\) is bosonic and independent of these fermion and superghost charges.

| current product | OPE exponent from these factors |
| --- | ---: |
| \(j_Aj_B\), \(A\ne B\) | 0 |
| \(j_Aj_A\) | 1 |
| \(j_A e^{-\phi}\Delta S^{\dot\alpha}\), either dotted weight \((+,-),(-,+)\) | -1/2 |
| \(j_A \tau^\mu S^\beta\), the matter part of one-raised \(w^0\) | +1/2 or -1/2 |

The last line follows by picture raising: the \(\psi^\mu\partial X_\mu\) term changes \(S^{\dot\alpha}\) to \(S^\beta\) and excites one twist. In the raised vertex the \(H_1,H_2\) weight is \((+,+)\) or \((-,-)\), and the ghost exponential is absent. Other regular ghost completion terms from one application of \(X\) do not make this exponent worse. This table is independently enumerated in the accompanying script.

At a **single isolated** BCC puncture, with all other punctures a fixed positive distance away, a cluster of \(m\) distinct extremal integrated currents is bounded in absolute value by a constant times \(\prod_{i=1}^m|z_i-u|^{-1/2}\) in a compact local section. Their pair exponents are nonnegative. Hence its small-arc integral is \(O(r^{m/2})\), including nested collisions. In particular there is no compact isolated endpoint residue. This is sharper than inferring the absence of an endpoint from the spectrum of on-shell ground states alone.

For completeness consider picture changers. The potentially singular matter term of \(X=\{Q_{\rm BRST},\xi\}\) is \(e^\phi\psi\cdot\partial X_{\rm matter}\): against the current the superghost exponent is \(+1/2\), while the spin-field contraction with \(\psi\) has worst exponent \(-1/2\), so the combined exponent is nonnegative. Terms with \(e^{2\phi}\) have \(+1\) against the current; their first derivatives do not create a pole. The \(c\partial\xi\) term is regular. A vertical interpolation uses differences of \(\xi\) insertions, which have regular OPE with these currents. At separated punctures, including the ordinary compact vertical faces, these facts support sliding the global current through \(X\) or through the \(\xi\) differences. A convenient local picture choice raises each \(w\) once, leaving the remaining picture insertions away from all punctures. The \(\psi\partial X\) contraction at a single \(w^{-1}\) puncture is finite because the ghost factor contributes \(+1\) and the two twisted matter factors contribute \(-1/2\) each. We have not constructed an admissible global PCO section; double picture changes on the same puncture and spurious poles at simultaneous boundaries are not covered.

The boundary current \(Q^{+\alpha}_A\) is preserved on the D3 and broken by the D(-1) (SWY (2.21)–(2.22)). Its bulk contour can be deformed in the disk interior, with the preserved D3 boundary contribution cancelling between the two chiral pieces. This argument is for that global charge, not an assumption of single-valuedness of the individual holomorphic current across a twist. The isolated endpoint estimate above and the same-spin current pair regularity justify the elementary contour transfer on regular compact cells. Four equal-spin charges on the extremal on-shell closed graviton select the scalar component which couples without exact modes on the pure D(-1) (Green–Gutperle (7.10)); in the usual chiral on-shell conventions its matrix element is the \(\theta^4\) kinematic tensor. The opposite extremum works identically. This is the same scalar/graviton supersymmetry map for the pure and the **regular transferred** mixed disks; normalizing by the pure matrix element removes its absolute sign convention. This comparison requires generic nonzero closed momentum before the low-energy Taylor coefficient. It does not assert the physical zero-momentum picture isomorphism for all open string auxiliary states.

## Conditional integrated leg weighting

If the above contour transfer extends to the finite projected mixed coefficient in the same subtraction used by the scalar input, then its ratio is the scalar one,
\[
\frac{\delta V_G}{V_G}
=\frac{g_B U}{8\pi}\,Q_{\rm kin} H(Q_{\rm kin}),\qquad
Q_{\rm kin}=\alpha' h,\quad
H(q)=\frac{\Gamma((1-q)/2)}{\sqrt\pi\,\Gamma(1-q/2)} ,
\]
where \(H(0)=1\). This is D313/D348/D390's singlet result and is the slope used in D381. The claim is conditional on finite matching across factorization, not deduced from the local OPE table alone.

Put \(y=1/g_B\), \(a=(16\pi^3y)^{-1}\). After the leading odd and \(\chi\) integrals the radial \(U\) density is proportional to \(U^2e^{-aU^2}dU\) (SWY (3.3), (3.12), (3.13) with zero extra photon insertions). Exactly
\[
\langle U\rangle=\frac{\Gamma(2)}{\Gamma(3/2)\sqrt a}=8\pi\sqrt y,\quad
\langle U^{-1}\rangle=\frac{\Gamma(1)\sqrt a}{\Gamma(3/2)}=\frac1{2\pi^2\sqrt y}.
\]
The hypothetical full mixed leg therefore yields \(y^{-1/2} Q_{\rm kin}H(Q_{\rm kin})\), which has no zero-extra-momentum term. At the next derivative order the two legs give \(2\alpha'h/\sqrt y\), while the pure disks' Gaussian phase gives \(-\alpha'|P+Q|^2/(2\sqrt y)\). Their sum is \(\alpha'(h-P\cdot Q)/\sqrt y\), exactly the already reported D381 leading \(D^2R^2\)-to-\(R^2\) ratio. This is a consistency test of the conditional regular-leg weighting, not a new full-amplitude result. Absolute normalization, the corrected vacuum density, and the uniform coefficient extraction still matter. The script checks the charge arithmetic and exact moment factors without fitting a protected value.

## Explicit failure of the isolated-bound argument at the joint boundary

When both boundary-changing punctures coalesce, the small-current integrals above need not suppress the original degeneration. In the ordinary -1 picture, the \(\bar\Delta\Delta\) twist exponent is -1/2 (SWY A.36–37), and the two dots have spin exponent -1/2 for opposite weights or +1/2 for equal weights. The superghost exponent is -1. The total possible exponents are thus -2 and -1. For a once-raised pair, the twist/excitation contraction can have exponent -3/2; combining with its spin weights gives the same possible worst powers. A mixed raised/unraised pair has a worst bound -1 (the leading coefficient can vanish).

At the joint scaling \(u-v=O(r)\), \(z_i-u,z_i-v=O(r)\), a current can contribute two endpoint factors \(r^{-1/2}\) rather than one, i.e. \(r^{-1}\). Integrating \(m\) such currents gives \(r^m r^{-m}=1\), not the isolated \(r^{m/2}\) gain. The surviving \(-2/-1\) degeneration is not bounded away by this argument. Ghost insertions, retained and exceptional-state poles, and the actual local-coordinate factors in the sewn measure decide its finite part. Replacing \(X\) by a vertical \(\xi\) difference does not provide a general positive power of \(r\) in this limit. These are power bounds, not a claim that every possible leading monomial is nonzero or that a defect exists. Absolute exponents alone do not determine the global integration chain.

Consequently the actual simultaneous BCC confluence, the complementary sewing region, the source/measure Jacobian and the centered vacuum correction have not been calculated together. D369's actual leading cohomology is valuable but its corrected effective quantum measure and regularity constraints remain open. D390 similarly finds fixed-separation cylinder and measure checks without a complete integrated section. The **physical** \(R^2\) relative half-order remains undetermined by this direct calculation. No deduction from the assumed protected modular value has been used to estimate any missing term.

## Further limitation on the ordinary retained block

There is a useful exact selection rule even though the previous double-endpoint power bound does not close the finite integral. After the \(w,\bar w\) singlet projection, a clustered subset of \(m\) of the four extremal currents has representation
\[
(\mathbf{m+1},\mathbf1,\Lambda^m\mathbf4)
\]
under the local \(SU(2)_L\times SU(2)_R\times SU(4)\), where the dimension \(m+1\) is the highest spin \(m/2\). For the unraised pair with opposite dotted weights the fused bosonic spin charge (undoubled) is \((m/2,m/2,\sum_{A\in I}s_A/2)\), and the actual superghost exponential has charge \(-2-m/2\). For each subset of distinct \(A\)'s, its matter conformal weight exactly cancels the superghost weight, \(\frac12|q_{\rm spin}|^2-\frac12 q_\phi(q_\phi+2)=0\). In particular the high-picture \(m=4\) term has spin weight 4 cancelled by ghost weight -4: it is wrong to dismiss this fused term as too massive merely from its spin weight. These are possible leading exponential charge/weight channels, not full BRST states.

In the **standard-picture ordinary** zero-momentum retained block from the massless NS/R fields (SWY (2.14)–(2.20), (4.1), plus its scalar gauge/auxiliary zero modes), there is no such representation for \(m=2,3,4\). The ordinary NS matter is \((\mathbf2,\mathbf2,\mathbf1)\oplus(\mathbf1,\mathbf1,\mathbf6)\), the exceptional NS gauge modes are scalars, and its R ground-state matter is \((\mathbf2,\mathbf1,\mathbf4)\oplus(\mathbf1,\mathbf2,\overline{\mathbf4})\). The same representation test excludes their inclusion in the zero-momentum D3 ordinary block. At \(m=0\), a singlet extraordinary scalar/ghost exchange may remain; at \(m=1\), the exact undotted Ramond mode is present, so its retained subtraction may matter. This excludes ordinary **retained ground-state** channels for the other subsets, not their finite cancelled-propagator or high-picture terms. In particular picture changing at the collision can fail to be an isomorphism off shell and at zero momentum. If the single-endpoint contour proof leaves a defect, the next finite calculation should distinguish these two lowest ordinary channels from exceptional/contact and massive terms, not posit a spin-two ordinary light exchange. The script checks all 16 subsets' fused weight cancellation, rather than identifying a nonzero boundary contribution.
