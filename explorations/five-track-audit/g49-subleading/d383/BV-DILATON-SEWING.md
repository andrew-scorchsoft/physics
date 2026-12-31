# D383 — A sharper dilaton seam test from December 2026 primary literature

**Status:** exact topology, framing and projected error diagnostics; no extension to the full physical type-II D3/D(−1) coefficient. This note supersedes the possible impression in BV-BACKGROUND that the most recent dilaton-theorem literature is the 2024 review. No specialist has reviewed this note. The underlying actual physical source identity remains conditional.

## 1. Two particularly relevant primary papers from December 23

* [Atakan Hilmi Fırat, 2612.39791v1](https://arxiv.org/pdf/2612.39791v1), pp. 5–6, equations (18–21), proves the closed bosonic local-coordinate-independent insertion identity through the index of a tangent vector field. Equation (21) gives the proposed corresponding **bosonic open-closed** fiber identity by extending the geometric phase argument, for stable underlying surfaces satisfying `2g−2+n_c+b+n_o/2>0`. The author's discussion does not complete the harder open-closed string field action theorem: vacuum vertices, nonphysical internal endpoints, quantum relative integration cycles and the superstring vertices are not established by (21).
* [Raji Ashenafi Mamade, 2612.39804v1](https://arxiv.org/pdf/2612.39804v1), §§2–3, gives the equivalent relative Chern-number construction for arbitrary local coordinates. In §4 (4.1–5) the **superstring NSNS ghost-dilaton sign** is resolved by a restricted BRST-exact shift (see §3 below). Its application to the full amplitude is explicitly not completed: the last two paragraphs of §4 identify PCO positions, vertical corrections and superghost-zero-mode issues, including the earlier odd–odd torus one-point discrepancy. This is not a claim of a physical mixed type-II superstring all-topology Ward identity. The background variation in physical coordinates also changes the slope; see [DILATON-BACKGROUND](DILATON-BACKGROUND.md) §2.

Both sources were opened at v1, including the actual equations and caveats; their conclusions are not inferred solely from their abstracts. They sharpen the 2024 review [Sen–Zwiebach, 2405.19421](https://arxiv.org/pdf/2405.19421), §5.7 and open problem 6. Earlier [Zwiebach, hep-th/9705241](https://arxiv.org/pdf/hep-th/9705241), §9 (9.2–9.9) already identified the need to transport an empty disk vacuum term and induce an open-field shift from the disk open/closed transition vertex. Nothing in the new closed bosonic proof alone eliminates these components. D383 does not claim the corner-count identity itself as novel.

## 2. Exact geometry and stable/unstable sectors of the sewing test

Let an oriented bordered worldsheet have genus g, b physical boundary circles, n_c closed punctures and n_o open punctures. An interior puncture is excised by removing a coordinate disk. A boundary puncture is excised by removing a coordinate semi-disk meeting a true boundary. For the unpunctured surface, the constant Fradkin–Tseytlin curvature coupling is fixed by the full Gauss–Bonnet functional (with sign chosen for `exp(−Φχ)` in the path integral):

    χ = 2−2g−b = (1/4π) ∫ R^(2) dA
        + (1/2π)∫_boundary k_g ds + (1/2π) Σ corners (π−θ_j).

Here Φ=log g_B. Removing an interior disk lowers χ by one; removing a boundary semi-disk does **not** lower χ. Thus the ordinary Euler number of the excised surface S is χ−n_c. Merely applying Gauss–Bonnet to S cannot produce the canonical `n_o/2` contribution to the soft source. The needed relative framing has a precise geometric mechanism.

Independently of Fırat's vector-field argument, double S along the remaining true-boundary arcs B (do not glue the puncture half-circles). A whole boundary component with no open punctures is a circle of Euler number 0, while a boundary interrupted by k≥1 punctures consists of k intervals, Euler number k. By the cell-decomposition gluing identity,

    χ(B)=n_o,   χ(Double_B S)=2χ(S)−χ(B)=2χ−2n_c−n_o.

Equivalently, the double of the unexcised bordered surface has genus 2g+b−1, and there are 2n_c+n_o ordinary puncture holes in its excised double. The relative fiber Euler number is precisely

    χ_rel = χ(Double_B S)/2 = 2−2g−b−n_c−n_o/2.               (1)

For a single boundary notch locally in the upper half-plane, the clockwise half-circle has signed tangent rotation −π and the two right-angle corners each add +π/2. This confirms χ(S) itself is unchanged. On doubling, the half-circle has become part of a complete removed circle, contributing −1 to the doubled χ. Fırat (21) obtains the same extra −n_o/2 by rotations of the preferred phase vector, rather than by doubling. **It is not a doubling theorem for the whole BCFT**: D3 and D(−1) boundary conditions, BCC insertions, spin structures, superghosts, and PCO sections must still be handled in the quantum forms. The double computes only the required relative geometric invariant.

Under the sign conventions of BV-BACKGROUND, the canonically normalized vertex weight is `e=−χ_rel = −χ+n_c+n_o/2` (also [Sen–Zwiebach 2405.03784](https://arxiv.org/pdf/2405.03784) eqs. 5.36–38). Fixed dimensionless CFT moduli and normalized external insertions imply that differentiating the explicit g_B powers gives e times that vertex. The additive sewing checks do not depend on the sewing length:

* Closed sewing reduces the sum of Euler characteristics by 2, and reduces the sum of closed punctures by 2.
* Open sewing reduces the sum of Euler characteristics by 1, and reduces the sum of open punctures by 2.
* Hence e of the sewn graph equals the sum of e's of its constituent vertices, including self-sewing. There is no genuine additional scalar Euler factor for the strip/tube in this canonical normalization. Moving-stub and kinetic variations still follow [SEWING](../d379/SEWING.md) and [DILATON-BACKGROUND](DILATON-BACKGROUND.md).

For the particular hard cells one encounters:

| Surface and original punctures (before the dilaton mark) | e | Fırat (21) stable range? |
|---|---:|---|
| Empty vacuum disk | −1 | No |
| Disk, one open tadpole/auxiliary puncture | −1/2 | No |
| Disk, two BCC ground-state punctures | 0 | No |
| Disk, one closed puncture | 0 | No |
| Disk, two BCC plus one open external photon | 1/2 | Yes, as a geometric bosonic statement |
| Disk, two BCC plus four open photon punctures | 2 | Yes, same limitation |
| Empty annulus | 0 | No |
| Annulus, two BCC | 1 | Yes, same limitation |
| Empty three-boundary planar vacuum vertex | 1 | Yes, fiber statement only; actual vacuum/PCO measure not evaluated |

The **zero-weight two-BCC disk** is a critical holdout. It is the underlying kinetic/boundary transition sector of the retained field calculation; adding a dilaton puncture might make the marked disk stable, but that is not the stability condition on the *unmarked* surface in (21). Its source is tied to the open propagator, gauge constraint and exceptional fields. The exact geometry determines its canonical target (`e=0` at fixed dimensionless CFT data); the theorem does not tell us its physical mark. As a diagnostic, forgetting all semi-disk phase contacts in the canonical derivative would use e_wrong=e−n_o/2, giving −1 instead of 0 on the two-BCC disk. The physical D(−1) action disk is independently calibrated in [DILATON-BACKGROUND](DILATON-BACKGROUND.md), not by extrapolating (21) to the vacuum sector. The table's stability statements apply only to this geometric theorem; no claim is made that it computes all correlators in the cases marked Yes.

## 3. Type-II representative: an explicit local failure of the naive horizontal argument

Mamade §4 is particularly useful here. In the (-1,-1) picture the NSNS ghost-dilaton can be written D=−Qχ with the primitive in eq. (4.2); χ is not a state in the restricted Hilbert space (the same relative-cohomology issue as in the bosonic theorem). After picture raising, (4.3) gives

    χ^(0,0) = χ_b + W,
    χ_b = −(∂c−∂bar cbar)/2,
    W = c ∂φ − cbar ∂bar φbar.

φ is the bosonized superghost, **not** the spacetime dilaton Φ. The change from D to D'=−Qχ_b is +QW, with W in the restricted small Hilbert space. Equation (4.5) yields the bosonic-sign `c∂²c` piece and remaining terms that are killed by the pair of position antighosts in a horizontal chart with all other insertion points independently fixed. Therefore the geometric bosonic factor is indeed the correct *horizontal candidate* for stable compact type-II cells. It is not justified to infer that the total integrated physical mark is just this candidate.

One can see directly why using that pair of antighosts to dispose of the shift is insufficient. The descent form on a codimension-one collar involves **one**, not two, position antighosts. By b(z)c(w)~1/(z−w), the b contour of the holomorphic W gives `∂φ`; the conjugate has the corresponding minus sign. With canonical `φ(z)φ(w)~−log(z−w)`, the OPE with a picture-changing term containing `exp(a φ)` has residue

    ∂φ(z) exp(a φ(w)) ~ −a exp(a φ(w))/(z−w).                 (2)

In particular the matter-supercurrent piece `exp(φ) T_F^m` of the PCO gives residue `−exp(φ) T_F^m`. Other PCO terms and exact-vertex contributions are required for the completed sum; (2) is **not** an evaluated BCC amplitude, nor evidence that the net residual is nonzero. It is a local exact obstruction to treating the primitive as a ghost-number c-number at all collar ends. On vertical pieces the PCO section changes and `X(z')−X(z)={Q, ξ(z')−ξ(z)}`. The on-shell full-amplitude BRST argument must include the corresponding vertical interpolants as well as the boundary degeneration terms, precisely the qualification in Mamade (4.4–5) and its closing discussion. Nothing in the source derives their values for mixed BCC Ramond/NS/exceptional sewings. Fırat's suggestion of an extension to supersymmetric cases does not fill that gap.

To state the missing identity at the level needed here, label an unmarked hard cell C in the D3/D(−1) calculation, with base moduli, a choice of local coordinates, and source and retained-pole projectors carried as data. Let `ω_C` denote its unmarked top form, and define `I_phys(C)` by the actual marked physical soft dilaton wave, with its soft factor normalized to ∂Φ, its explicit fixed-M slope metric/source variation removed, and *with the same* external wave and finite subtraction. Define the precise **Euler/contact deficit**

    B_C = I_phys(C) − e_C ω_C.                               (3)

This is an equality of integrated fiber forms on the base (for unstable cells use the common regulated kinetic/vacuum representative). On a stable compact chart where the assumptions of the horizontal ghost calculation hold, the ghost-marked part of (3) is reduced to the PCO/vertical/collision forms of the restricted QW shift and the transport of the contact/retained projector. Boundary faces between cells have opposite orientation, but their marked forms need not agree if the retained field and its interacting exceptional source have been suppressed on either side. The required condition is equality of the **complete projected boundary descent form** (including the PCO chain and the one-antighost W term), not merely equality of the unmarked Euler numbers. One can derive Stokes reduction patchwise from the BRST variation of the forms; applying it globally requires the common glued source chain. Underlying vertex variations that are BV exact in the glued problem do not license individually discarding a boundary term on a hard subregion. The general exact separation into relative cohomology remainder, moving-cycle flux and BV-exact transport is given in [BV-BACKGROUND](BV-BACKGROUND.md) (2–4).

There are two additional holdouts even if the missing NSR descent forms match: the physical limit of the finite-momentum dilaton wave must approach this ghost plus metric source with the external frame and light fields transported, and a dominated or explicitly compensated limit must control the noncompact light integration. The regular SWY radial class passes these transport and tail tests in BV-BACKGROUND §5.1 and DILATON-BACKGROUND Appendix A; neither test covers an arbitrary new compact marked vertex or a nonuniform profile. No global off-shell open-closed background independence theorem is assumed in (3).

## 4. Exact projection of a missed Euler/contact coefficient onto the D379 decision

Suppose a relative charge-one half-order component has unmarked coefficient β sqrt(g_B) in the normalized four-photon row. If (after subtracting the slope and other known field-coordinate variations) its physical ∂Φ mark differs from the target by `δ e × β sqrt(g_B)`, then in the physical tangent operator `D=y∂_y=−∂Φ` it induces `d=−δ e β/√y`. With correctly transported RR source, [DILATON-BACKGROUND](DILATON-BACKGROUND.md) (3) gives exactly the enhanced contribution

    E_miss = +4π δ e β .                                    (4)

This uses D379's `F_normalised` convention and assumes this missing row enters the ordered anti-holomorphic scalar mark, with no further noncommuting/source-dependent terms. The check follows because D Q₁=−2πy Q₁, so the first-order defect is 2dD Q₁. Missing all boundary-puncture phase contacts would have `δ e=−n_o/2`, hence `E_miss=−2π n_o β`. A constant fugacity factor 1+β sqrt(g_B) differentiated nowhere has `δ e=−1/2` and the same formula yields `−2πβ`, agreeing with the independent BV countermodel. This is a normalisation diagnostic only: neither omission is shown to occur in the actual physical amplitude. The total of all complete B_C, with the actual SWY light integral and source combinations, is what must vanish in the projected row. Equation (4) explains why an order-half single-soft collar defect is not negligible just because the bare genus weights are integer.

## 5. Decision

We have a narrower route than generic background independence: (i) the exact constant coupling-dependent unintegrated Euler weights with canonical field normalization, (ii) their precise open corner index and additive hard-sewing compatibility, (iii) the newly established NSNS horizontal ghost sign and geometric candidate, (iv) an explicit non-c-number descent collar OPE, and (v) the quantitative enhancement of any resulting marked discrepancy. These are valuable reductions; they do **not** prove the physical mark on stable bordered type-II surfaces, nor the unstable mixed two-point/exceptional sector, nor the complete soft limit. A decisive continuation should compute the projected `B_C` for the marked mixed BCC cells and their exceptional companions using the shifted ghost representative, its W collar descent, and actual vertical PCO forms, and verify their cancellation against common propagator and local-source derivatives. It should separately match the finite-q physical dilaton and RR sources (DILATON-BACKGROUND, RR-ORDERED). The answer cannot be extracted by citing a closed bosonic topological theorem alone. No nonzero physical E or physical half-order cancellation has been established.
