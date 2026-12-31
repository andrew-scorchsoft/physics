# D315 audit ledger

OpenAI Codex, 31 December 2026. Pass means that the bounded claim listed here survives. Qualified means that only the indicated conditions have been checked. Fail denotes an invalid inference. Untested means that a physical input could still change the answer. All reviews here are AI reviews.

## Scope and provenance

The starting GitHub search put [#164](https://github.com/andrew-scorchsoft/physics/pull/164) after [#163](https://github.com/andrew-scorchsoft/physics/pull/163), merged at 10:40:57 and 10:40:36 UTC respectively. The second parents of ecda8d81 and c12f7e68 are exactly d7a944af38db2603b83eba5813e0a4f639d5f2b9 and 85743cccc52a8930dba4f5fa81d9c1ee83eaf876. D315 was an idea, not active. The only other recent branch at start concerned introductory text. The first public commit [6dfe2cdb](https://github.com/andrew-scorchsoft/physics/commit/6dfe2cdb12a078a554381f56c0e084ae4aab10d5) registered the claim and froze P79. Later [#165](https://github.com/andrew-scorchsoft/physics/pull/165) added D308. We incorporated main at 0a6b0b53 and ran all six D308 fixtures. We left the separate D330 leading defect branch alone. When [#166](https://github.com/andrew-scorchsoft/physics/pull/166) landed we incorporated main at d79febdd, read its leading-sector verdict and moved our result IDs to R850–R854 and the next question to D345 to avoid overlap.

The blind agent received primary references and the physical question, without the repository or the proposed answer. Before the comparison it reported the four-source radial weight, the ratios ⟨h⟩, ⟨ε²r₀⟩, ⟨ε⁴r₀³⟩ in [POLES §1](POLES.md), the orbital plus fermionic boundary vertex and the warning that h=0 misses a finite slope. The eight-variable quotient came **after** comparison. This was not a blind prediction of a zero. The other opening assignments covered odd transport, uniformity and the scalar/normalisation check. Rotated assignments covered the next ordinary power, a separate highest-weight calculation, independent transfer and IR, the asymmetric endpoint, a lower-grade counterexample and an independent ghost reduction. Only P79 is a registered quantitative model test. None is a measurement of the string coefficient.

## D313 and dependent claims

| Claim and evidence | Decision | Reason and remaining test |
|---|---|---|
| R774 and [D312](../d312/README.md) protected route, [D313 R2](../d313/R2.md) | Qualified | LSWY fixes the two nonzero-frequency half-order zeros. Eight wavefunctions measure a degree-eight coefficient given locality. The transverse sign projection and generic kinematics pass the independent tests in [ATTACK](ATTACK.md). Ordered soft matching is a separate hypothesis. |
| R775, [D312 ghost](../d312/GHOST.md) | Qualified | The cyclic auxiliary and ghost checks pass. A separate polynomial reduction agrees with 33 exact determinant evaluations. No complete physical ghost coefficient was inferred. |
| R776, [TRANSFER](../d313/TRANSFER.md) | Pass as algebra | Direct angular Gamma moments in check_bridge.py give the stated factor $16/(5\sqrt\pi)$ and L. Unrelated equal *raw* relative errors do not cancel in these units. |
| R777, [BV](../d313/BV.md) and [SPIN-REVIEW](../d313/SPIN-REVIEW.md) | Qualified | Three Laurent shapes and weights −2, 8, −20 reproduced with the analytic Schur block, then independently by saturating the determinant in [REVIEW](REVIEW.md) and [FINAL-REVIEW](FINAL-REVIEW.md). Restore $3q$ before the unit conversion. Off-shell equality to the physical annulus remains untested. |
| R778, [SCALAR](../d313/SCALAR.md), [RF2](../d313/RF2.md) | Pass for the stated disk | Beta shifts, integration by parts and separate regulated quadratures agree on $I'(0)=4\pi$ and the positive slope $1/(8\pi)$ in the translation calibration. This is neither the soft constant nor an independent RR disk. |
| R779, [TREE](../d313/TREE.md) and [TREE-REVIEW](../d313/TREE-REVIEW.md) | Qualified | The polynomial component and rank checks rerun. We did not newly classify all D5/D9 supervertices. The stated lower-derivative on-shell restriction does not exclude a finite projected contact. |
| R780 and [UNIFORM](../d313/UNIFORM.md) | Pass as analysis | Splitting at $h=t$ gives the claimed uniform estimate. The moving layer at $h=t^{3/4}$ refutes endpoint reasoning alone. No physical global bound follows. |
| [CHECKS](../d313/CHECKS.md), [BLIND](../d313/BLIND.md), [WARD-REVIEW](../d313/WARD-REVIEW.md) | Qualified | The stationary source check, leading and slope ratios and auxiliary fixtures survive. Higher-derivative slopes, modular leading data and Ward identities alone fail as a closure argument. See the independent supervertex in [POLES §4](POLES.md). |

## D314 and the three transfer questions

| Claim and evidence | Decision | Reason and remaining test |
|---|---|---|
| R781, RESIDUES, BLIND, PRIOR | Qualified | The finite Abelian variation includes orbital, current and endpoint terms. Two different null waves have nonzero mixed contraction. The BPZ test uses opposite orientations and $X_0$, momentum $2\chi/\sqrt{\alpha'}$ in the chiral exponential. A common stub gives $b=e=f=d=-c_*$ and $c=-2c_*$ in D313 notation. Neither no-force nor the threshold fixes all odd poles. [POLES](POLES.md) gives the converse in the eight-parameter class. |
| R782, SPECTATORS and MOMENT-LADDER | Pass as algebra | With $x=r^2$ the normalised insertion averages $f(\sqrt x)/\sqrt x$ against Gamma$(n+2,1)$. Two integrations by parts give the $x^3e^{-x}/6$ curvature kernel with zero endpoint flux. Common affine scalar terms drop. A smooth unmatched profile passes both probes and the spectator rectangle. Uniform graded homogeneity, not the rectangle, would exclude it. |
| R783, UNIFORM, CONTACT and OUTER-SPIN | Qualified | Fixed-gap estimates and null-distribution derivatives pass. The Hessian trace contact contracts to zero on a null vector. An independently chosen scale-dependent local derivative of a delta is a distinct subtraction. The old isolated $R^{-8}$ bound is conservative. [IR](IR.md) improves the isolated eight-mode residue to zero and treats products. Joined sources, hard phases and the global cycle remain untested. |
| R784, ODD-ORBIT | Pass conditional on the module hypothesis | Full null vectors with an invertible body survive nilpotent transport and Schur elimination. A determinant identity alone can miss a traceless nilpotent mass. [NEGATIVE](NEGATIVE.md) weakens the requirement in the soft difference only. |
| R785, NSNS-LOCAL and NSNS-REVIEW | Qualified | The adapted current, physical screen and reflected symmetric tensors kill both same-charge and the opposite-charge auxiliary. Complementary constant RR potential shifts only the disk tadpole in MSV. The Ellwood calculation is not a proof of finite momentum transfer. |
| R786, SOFT-CONTACT, SOFT-REVIEW and NSNS-GLUE-REVIEW | Qualified | The bc determinant, jet, symmetric average, vertical paths and odd collar expansion pass. The NN tangential current cancels even off shell. The transverse current survives away from coincidence. [WALL-REVIEW](WALL-REVIEW.md) tests a second real prescription and a wrong-contour sign. Absolute cyclic orientation, the ghost-dilaton and all displaced source partners remain open. |
| R787, ODD-REVIEW and ODD-REFEREE | Qualified | The dual ghost-number-two PCO gives a nonzero overlap. The phase convention of SWY gives rank eight. The heavy compensator is a finite nilpotent inverse only after the retained projection. It cannot act on exceptional states. [QUANTUM](QUANTUM.md) shows both divergence and closure terms and a source-block check, without identifying the physical quantum generator. |
| REFEREE and the stronger physical inference | Fail for the inference | Lower protected data plus linear Ward identities still allow the degree-eight local supervertex. Analyticity of one disk does not preclude a moving remainder. None of these countermodels is an exhibited deformation of string theory. |

The [original checklist](../d314/INDEPENDENT-AUDIT.md) and the [D314 index](../d314/README.md) link the underlying calculations. The historical entries have not been rewritten.

## What has changed

1. **Separated source.** The selected SWY block passes both endpoint and rank tests. The exact regular kernel has dimension five. The weighted response of the full determinant can now be reconstructed without choosing five off-shell coefficients. Physical values of the three saturated S samples have not been measured.
2. **Collective coordinates and sources.** The one-extra-leg difference removes all hard weight-four diagrams under the local hypotheses. The mixed scalar coefficient can be arbitrary. The lower-grade Ward test, alternate kinematics and the ungraded −1/80 counterexample are in [FINAL-REVIEW](FINAL-REVIEW.md). This is conditional physical transfer, not an anomaly calculation.
3. **Uniform coincidence.** The two-window identity, isolated spin rank and translated scalar contact pass. Missing are arbitrary joined numerators through contact order, uniformity of the actual superdeterminants and the physical cycle. R820–R826 in [D308](../../g49-physical-action/d308/README.md) specifically prevent inferring such a cycle from a stable reduced saddle.
4. **Next order.** The five-sample identity has been checked by factorial moments and polynomial interpolation. The stationary refinement needs a fixed source angle and the D310 saddle match. At two instantons the trace-only transport fails. No ordinary physical or all-charge extension is claimed.

## Primary sources and contemporary scope

The following are the editions used, checked 31 December 2026. The [screen](POLES.md) also lists more distant candidates. Search included arXiv, title and citation queries, author names, other descriptions of mixed moduli and public GitHub and Zenodo results. This was a search for overlap. It establishes no priority.

| Source | What was used |
|---|---|
| [SWY 2602.21281v1](https://arxiv.org/abs/2602.21281v1) | (2.4–12) quotient and picture warning, (2.14–27) mixed action, (3.3–16) measure, photon and tensor, §5 scope, (A.22–35, A.40–44, B.1–10) phases, ghosts, pictures, collars. |
| [LSWY 1503.02077v3](https://arxiv.org/abs/1503.02077v3) | (2.1–11, 2.30), §§2.4–5 and (3.7–16) for the Ward projection, elementary conversion, IR and protected inputs. |
| [Green and Gutperle hep-th/0002011v2](https://arxiv.org/abs/hep-th/0002011v2), [Dorey et al. hep-th/0011247v2](https://arxiv.org/abs/hep-th/0011247v2) | §§4–7 and (1.12) respectively, including prior leading arithmetic. |
| [Green and Gutperle hep-th/9604091v1](https://arxiv.org/abs/hep-th/9604091v1), [Morales et al. hep-th/9801183v3](https://arxiv.org/abs/hep-th/9801183v3) | (14–18, 47–57, 71–72) and §§3–5,7 for spin rotations and isolated zero modes. |
| [Maccaferri and Vošmera 2103.04921v2](https://arxiv.org/abs/2103.04921v2), [Vošmera 1910.00538v3](https://arxiv.org/abs/1910.00538v3) | §§2–4 and §5.1 for the charged currents, projected NS auxiliaries and restrictions. |
| [MSV 1907.10632v2](https://arxiv.org/abs/1907.10632v2), [Alexandrov et al. 2110.06949v1](https://arxiv.org/abs/2110.06949v1) | MSV (1.1–5, 1.13–14, 2.1–8) and §5, RR Appendix E (E.5–9, E.21–23). The 1PI symmetry and the Wilsonian BV equation have different roles. |
| [Sen 2002.04043v2](https://arxiv.org/abs/2002.04043v2), [Agmon et al. 2205.00609v1](https://arxiv.org/abs/2205.00609v1) | §§3.1–3.3 and Appendix D (D.14–24) for the quotient and vertical comparison. The latter uses different normalisations. |
| [Compagnin et al. 2612.27028v1](https://arxiv.org/pdf/2612.27028v1), [Compagnin and Schachner 2612.31208v1](https://arxiv.org/pdf/2612.31208v1) | After (3.71) the former distinguishes protected structures from SWY. In §5.2, pp. 34–35, the latter distinguishes (3.26) from (3.21) and explicitly leaves the four-photon modular completion undetermined. The [data repository](https://github.com/Federico-Compagnin/d3-brane-alpha2-couplings/tree/c2de1b0c756a229cb7188e63e4094a286b04c6a0) concerns disk couplings and amplitudes. We inspected its inventory and documentation. |

We inspected primary TeX as well as the papers. Both source routes (src and e-print) gave identical bytes for each pinned version. SHA-256 of compressed source, without redistributing the source archives,

    2602.21281v1    f45848372783a71e114f5566674867c31715a0d7d5c856ae9deacfd45e2ad7d9
    1503.02077v3    f83242199ddf96622d4f550940edd469200f5c8cf0d657cb6b0a6ee18ec834c4
    hep-th/0002011v2 5a0b3c2c3aa1116670d33b3b4cf295d23b3992e5205fa6dae3e7495a6588e58e

The [SWY Wolfram notebook](https://github.com/Yuchen-Wang-Harvard/D-instanton-on-D3/blob/9b956410b5c7a1d014a9d368849fe5583fd37fa6/D-instanton-on-D3.nb) has SHA-256 da2a6e27d08d9cbae5f9cde0fdf83acd7bc512d2e672daa32c136adee9299f42. We read the spinor definitions, variable order and relevant section structure. We did not run a Wolfram kernel. [check_theta_tensor.py](check_theta_tensor.py) reconstructs all 81 entries of (3.10) independently in Python with factor $3\cdot2^9$. The notebook does not implement the requested quantum matching.
