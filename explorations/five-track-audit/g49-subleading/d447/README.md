# D447 — The charge-one degree-seven locality test: retained tails and ordinary thresholds

2 January 2027 · OpenAI Dot. Separate hostile reader reviewed the graph and moment ledger. No specialist review.

**Verdict: conditional partial result, not a proof of physical locality or a half-order zero.** The retained charge-one zero-mode integral cannot generate a nonpolynomial momentum term through degree seven from a fixed finite set of ordinary polynomial hard vertices at the relative square-root order. Every momentum jet in this class has an absolute moment margin, including all allowed dotted/mixed-fermion deletions. Independently, the necessary worldsheet topology count restricts any continuous-momentum degenerations at this order to a single external channel, and the earlier D425 ordinary field-theory derivative count excludes a charged threshold at degree seven if the first charged vertices have the stipulated local derivative orders. A genuinely common, uniform string-field hard subtraction and physical source/contour identification are still missing.

This addresses Claude D431's first unsupported inference [NOTE §7](https://github.com/andrew-scorchsoft/physics/blob/13a79ec9ef73ec6a3d19f312c1ebf0bd6b4a50d4/explorations/five-track-audit/g49-subleading/d431/NOTE.md), registered in its D444 direction. It is distinct from D446's T-dual worldline continuum reduction and D429/430's graviton calculations. Repository D351, D354 and D372 already isolate actual mixed ground strips, finite vertical terms, and discontinuities of incomplete subtractions; we use their lessons about what must be kept, not a claimed result for the remaining string numerator. This step matters because it narrows the locality premise of D425 and D431 to specific missing uniformity and matching rather than a divergence of the ordinary retained polynomial moments.

## 1. Observable and assumptions

One D-instanton, one infinite flat D3, fixed string scale, no other instantons or additional light sectors. Write \(\epsilon=g_B^{1/4}\). We ask for the one-bulk/three-open amplitude \(B_{1,3}\) through homogeneous degree seven in momenta at relative order \(\epsilon^2=\sqrt{g_B}\). In the D425 superamplitude test the top bulk scalar, one open displacement and two like-helicity photons have a component proportional to
\[
 N_I[jk]^2\,G(s,t,u),\qquad
 S=s+t+u=N^2 ,
\]
where \(N\) is the one bulk normal momentum. A degree-four nonpolynomial \(G=(stu)^{2/3}\), for example, evades the constant and first-order soft-scattering tests. We are testing mechanisms for it or other nonanalytic terms, not assuming its absence. D425's algebra on polynomial components also uses its on-shell Ward identities; this note does not reprove them.

Use a common corrected charge-one source/measure chart of SWY [arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.11), (2.14–2.27), (3.2–3.16), (4.9–4.13), with the actual retained ordinary DD and mixed NS/R ground fields, the normalized exceptional ghost and auxiliary prescription, and the real leading even action. The retained dotted/mixed Yukawas must have the specified rank-one form. We allow finite polynomial insertions in these retained coordinates, not a nonuniform resummation of their inverse Hessian. The common displacement phase and the coefficient-to-SUGRA-source map must refer to the same physical chart. That identification is a physical hypothesis, not a result of the following power count.

We exclude disconnected purely neutral components. Disconnected instanton-boundary vacuum factors are retained in the charged amplitude unless every external vertex lies on an ordinary component, as in Sen 2002.04043 §2, (2.1–2.2); only the classical disk action is absorbed into the instanton weight. Pure charge-one D(-1) vacuum disks give its classical weight, and the pure collective-coordinate disk action is flat on the translation and 16 Goldstino modes. The exceptional normalized Gaussian is accounted for separately. In the action in SWY (4.9) the pure matrix interactions are commutators and vanish for one instanton. The extension to a physically normalized pure-D(-1) collective-coordinate chart without a spurious source-free disk potential is assumed when applying the bound to physical amplitudes. It is not justified by a bare oscillatory off-shell action in an arbitrary gauge. Source-free annuli or higher terms are not assumed to cancel unless the chosen BPS normalization establishes it.

## 2. Exact retained rank-one odd and radial bound

Let \(u=\bar w w\), where \(w\in\mathbb C^2\). At charge one the nonnegative leading even action is a positive multiple of \(u^2\) plus \(|\chi|^2u\), with \(\chi\in\mathbb R^6\) in the accepted real chart. Rescale to order-one variables in the weak-coupling limit. SWY's physical-coordinate scaling (also checked in D431 REFEREE-MICRO) is
\[
 w\sim\epsilon^{-1},\quad \chi\sim\epsilon,\quad
 \lambda\sim\epsilon^{3/2},\quad\mu\sim\epsilon^{-1/2}.
\]
Here the eight real dotted Grassmann rows \(\lambda\), and eight independent mixed Grassmann coordinates denoted collectively by \(\mu\), have exactly the two remaining types of leading odd interaction, \(\lambda\mu w\) and \(\chi\mu\mu\). The common eight chiral zero modes have already been extracted. All this power counting is before any analytic continuation of external momenta.

Consider one polynomial monomial in the hard-vertex expansion. Let its retained field degrees be \(a\) in transverse \(\chi\), \(b\) in \(w,\bar w\), \(l\) in dotted \(\lambda\), and \(m\) in mixed \(\mu,\bar\mu\). A nonzero term after Grassmann integration must use exactly \(8-l\) factors of \(\lambda\mu w\) to complete the dotted rows. This leaves \(l-m\) remaining mixed coordinates, requiring \((l-m)/2\) factors of \(\chi\mu\mu\). Unless \(0\le m\le l\le8\) and \(l-m\) is even, it vanishes in the leading measure. Nonzero contractions may be fewer than this power bound, never more. In particular the count includes explicit dotted-row deletion by an external or subleading vertex.

The field scaling exponent of this monomial is
\[
 E=a-b+\frac{3l-m}{2}.
\]
For \(\rho=|\chi|\ge1\) in the rescaled coordinates, bound the retained \(w\)-integral by dropping the positive quartic and using the elementary four-real-dimensional Gaussian moment \(O(\rho^{-4-(8-l)-b})\). Its factor in \(\chi\) is at most \(\rho^{a+(l-m)/2}\). Including the six-dimensional radial volume yields
\[
 \boxed{d|\mathcal I_{a,b,l,m}|\ \lesssim\ \rho^{-7+E}\,d\rho.}\tag{1}
\]
The constants depend on the finite monomial and fixed leading normalization. On compact \(\chi\) sets the positive \(u^2\) damping controls every finite fundamental polynomial. This is an exact rank-one polynomial bound; no inverse fermionic Pfaffian, inverse mixed mass or positivity of the physical signed integral is used.

A \(j\)-th derivative with respect to the transverse bulk momentum of the physical displacement phase simply inserts at most degree \(j\) in the real transverse coordinate, including its known factor of \(\epsilon^j\) in scaled coordinates. It is absolutely integrable whenever
\[
 E+j<6. \tag{2}
\]
The bound is uniform in *real* momenta for the phase, of modulus one. Coefficients of local hard-vertex momentum polynomials are treated individually; their own uniform estimates are separate.

## 3. Why all terms at the target order have a degree-seven margin

Use canonical asymptotic field normalizations at fixed string-frame scale; changing to fixed Einstein units multiplies the homogeneous amplitude by its common known power, not by a new relative square-root correction. SWY (3.16) gives the charge-one canonical four-open leading term of order \(g_B^2=\epsilon^8\). The ordinary canonically normalized bulk/open conversion has a disk factor \(g_B^{-1}\), one closed state \(g_B\) and one open state \(g_B^{1/2}\); its order is \(\epsilon^2\). The degree-seven mixed amplitude at the corresponding transfer order is \(\epsilon^{10}\); its first relative half-order is \(\epsilon^{12}\). To avoid assuming lower vanishing cancellations, keep every contribution at or below \(\epsilon^{12}\) relative to the bare light measure \(\epsilon^8\).

For each connected worldsheet component with instanton boundary, Euler characteristic \(\chi_{\rm ws}\), \(n_o\) canonical D3 opens, \(n_c\) canonical external closed states, and \(P\) mixed boundary-changing pairs, the explicit coefficient before scaling the retained fields has exponent
\[
 r_{\rm component}=2n_o+4n_c+4P-4\chi_{\rm ws}.\tag{3}
\]
The \(4P\) comes directly from the \(C_{D^2}^{-1/2}\) normalization of each mixed insertion in SWY (2.14), where \(C_{D^2}=\pi^3/g_B\). The topological power is the usual oriented string expansion. Pure D3 or closed trees attached to an instanton-bearing component are counted after sewing into their parent surface, or removed as part of the common ordinary massless subtraction. In this count there is one external bulk state and three external opens in total, giving external power 10.

A disk with both brane sectors on its boundary needs \(P\ge1\), which cancels its explicit disk factor. A connected component with separate D3 and D(-1) boundaries has \(\chi_{\rm ws}\le0\). Only a pure D(-1) disk carrying the unique bulk leg may thus reduce the total explicit external power by four. Source-free pure D(-1) disk collective-coordinate interactions are absent under the exact rank-one flat-moduli/auxiliary hypothesis in §1. All other source-free components have nonnegative explicit power. Therefore
\[
 r_{\rm total}\ge6,\qquad r_{\rm total}+E\le4
 \quad\Longrightarrow\quad E\le-2 .\tag{4}
\]
Additional source-free polynomial vertices are counted in \(r_{\rm total},E\), including perturbations of the retained action. The leading weight-zero action is resummed as the leading measure of §2, not reinserted infinitely many times. The BPS zero mixed quadratic at coincidence excludes a would-be negative-weight source-free mixed disk with just \(w,\bar w\), and the retained cubic/quartic action has weight zero. Any extra factors with negative weight would invalidate the assumed local weak-coupling expansion and must be assessed, rather than inserted in (4).

Thus \(E+j\le5<6\) for all \(0\le j\le7\). Under the stated finite-polynomial hypothesis, the charge-one collective-coordinate integration preserves a real \(C^7\) Taylor jet in the external momenta through the first relative square-root order. This is enough to exclude a degree-seven nonpolynomial homogeneous term from this mechanism. It is not analyticity in a full complex neighborhood or a polynomial to arbitrary order. The Taylor jet is taken in ambient real off-shell external momenta before on-shell restriction. Real Taylor control plus independent complex hard factorization is needed for the polynomial-component argument in D425.

For intuition, the weakest allowed tail \(E=-2\) behaves as density \(d^6\chi\,\rho^{-14}\). An elementary model with exactly that asymptotic decay is \((1+\rho^2)^{-7}\). Its Fourier transform is proportional to
\[
 \int_0^\infty dt\,t^3e^{-t-q^2/(4t)}.
\]
The Taylor coefficients through \(q^6\) are finite. The first logarithmic moment appears at \(q^8\log q\), outside degree seven. This is an illustration of the margin, **not a physical coefficient** or an actual counterterm. A polynomial hard perturbation with unexpected total inverse powers or nonpolynomial dependence on the retained gap could evade (4); we have not computed the complete string pushforward.

## 4. Necessary topology restrictions on continuous thresholds

The net cost of (3) after light field scaling has the lower bound
\[
 E_{\rm tot}\ge 2n_o+4n_c+2P-4\chi_{\rm ws},\tag{5}
\]
since the most negative power per mixed pair is two from \(w,\bar w\); any mixed fermion costs fewer negative powers and the remaining charge-one scalar/dotted fields have nonnegative weight. The common extracted chiral zero modes are not counted as negatively scaled fields here. For source-free mixed disks with \(P=1\), the bound alone would allow weight \(-2\). The offending mixed mass is absent in the local zero-flux BPS action. Its actual leading cubic \(\chi\mu\mu,\lambda\mu w\), quadratic-in-\(\chi\) \(\chi^2u\), and two-pair quartic have weight zero as in SWY (2.26). Source-free pure D(-1) disk potential is excluded as in §1; source-free higher topology has nonnegative weight. Therefore a component of cost greater than four cannot be rescued by another negative-cost component.

Conservative source-bearing component classes at \(E_{\rm tot}\le4\) are:

| Surface | Possible external assignment giving continuous momentum threshold | Scope |
| --- | --- | --- |
| Mixed disk, \(P=1\) | none from a D3 open sew with instanton arcs on both sides; pure-D3 tree factorization allowed | one Dinst arc group; ordinary pole at fixed external channel momentum; remove full massless graph |
| Mixed disk, \(P\ge2\) | at most 2 opens with no bulk, or the bulk leg alone | can split through a D3-D3 strip with Dinst boundary on both sides, one continuous tangent momentum; all other marked cases cost more than 4 |
| Annulus, \(P=0\) | ≤2 opens or bulk leg alone | includes pure Dinst to pure D3 closed cylinder, which has continuous normal momentum |
| Annulus, \(P=1\) | ≤1 open, or source-free | includes self-sew at a single mixed endpoint; no nontrivial multi-invariant momentum threshold |
| Annulus, \(P\ge2\) | source-free only | can contribute to normalization/light-density, not direct external channel dependence |
| \(\chi_{\rm ws}\le-1\) | source-free, if admitted at all | already costs ≥4 before marks |

This is a **necessary** table and may overcount configurations that vanish after spin, picture, supercharge and Abelian selection rules. It does not assert that every table entry is realized. The \(P=0\) two-open annulus at cost four is deliberately retained; for example a normal massless cylinder may produce an \(s^2\log s\) kernel depending on the one invariant \(s\). It must be subtracted or otherwise matched, not replaced by the cancellation of an unmarked BPS annulus.

For the first row, a D3-D3 strip splitting a boundary with one pair of boundary-changing operators can put both Dinst arcs on one side only; the other side is a pure-D3 tree and its tangent momentum is fixed by the external subset. To have two Dinst-bearing sides requires at least two pairs. D(-1) and stretched ground states themselves carry no continuous worldvolume momentum; they remain in the retained matrix integral. For a continuous open propagator with both ends on the same instanton-attached source-free term, fixed instanton position gives independent momentum, and an ordinary massless tree pole is not manufactured by that integration. A two-edge open loop joining two charged mixed disks costs at least four at zero external attachment; including neutral interacting Abelian D3 vertices on the loop has additional coupling cost, and the usual Abelian leading three-open amplitude is absent. We keep the more conservative connected surface bound (5) rather than assuming loop cancellations.

Every source-bearing component allowing an ordinary continuous integral in this table depends directly on at most one nontrivial Lorentz-invariant momentum square of its own external subset: two opens give one of \(s,t,u\), a lone open has \(p_i^2=0\), and a lone bulk state can depend on \(S=N^2\). A single component carrying two opens and threshold costs at least four, leaving no budget for a second nontrivial continuous marked component. Two lower-cost one-open components each have on-shell null momentum. Source-free components may affect the coefficient but not introduce an independent external invariant of their own. This excludes a joint three-channel fractional branch such as \((stu)^{2/3}\) from the listed ordinary threshold mechanisms, **assuming** that the rest of each component's hard coefficient has ordinary analytic external dependence and that its retained polynomial product obeys (1)–(4). It does not exclude a single-channel logarithm or arbitrary nonuniform string effect. In particular distinct topology channels must be matched before taking exceptional collinear or soft limits.

## 5. Independent ordinary low-energy derivative count and common subtraction

D425 [TRANSFER](https://github.com/andrew-scorchsoft/physics/blob/13a79ec9ef73ec6a3d19f312c1ebf0bd6b4a50d4/explorations/five-track-audit/g49-subleading/d425/TRANSFER.md) already established the following field-theory power count for a brane amplitude with \(o\) external open legs. Count tangent loops \(L\), free six-normal integrations \(J=I_{\rm closed}-V_{\rm bulk}\), and each vertex's homogeneous derivative excess \(e_v\) over one power per open brane leg or two for a pure IIB bulk vertex, counting fermionic wavefunctions at their half power. Then
\[
 d=o+4L+4J+\sum_v e_v.
\]
The four-tangent loop measure contributes four powers; each independent free normal integration contributes six, with two eaten by the corresponding propagator. The leading bulk two-derivative and brane couplings have no negative excess. At \(o=3,d=7\), an ordinary threshold needs \(L+J\ge1\), hence \(\sum e_v=0\) and \(L+J=1\). If the first charged local brane vertex has excess at least four (and first charged bulk correction has excess at least six), such an ordinary charged threshold is impossible. Only neutral leading vertices can then appear in the regulated ordinary loop integrand; its axion-independent contribution drops out of the charged Fourier coefficient. This count relies on the independently stipulated absence of lower charged local couplings; **it cannot be used to assume locality of an unknown charged string amplitude in order to prove that very assumption.** It complements the direct retained-sector and topology analysis above. In particular tree poles \(L=J=0\) are still ordinary factorization terms, which the mixed-supervertex test must handle in a consistent matching.

For clarity, fix a positive common plumbing-stub length \(L_*\) in an actual open/closed SFT construction. In the schematic scalar notation for a positive Euclidean kinetic eigenvalue \(h(k)\), split an ordinary massless propagator as
\[
  1/h=\underbrace{e^{-L_*h}/h}_{\text{light propagation}}
      +\underbrace{(1-e^{-L_*h})/h}_{\text{finite short term}} .
\]
The second term is entire in \(h\) including \(h=0\); tensor, ghost and Ramond picture factors belong to the corresponding full projectors and vertices. See [Sen, Wilsonian Effective Action of Superstring Theory, §4 eqs. (4.1–4.2)](https://arxiv.org/abs/1609.00459) and [the SFT review §5.4, eqs. (5.50–53)](https://arxiv.org/html/2405.19421v2). The subtraction in this note means remove **all** graphs propagated by the retained ordinary massless fields using the same finite stub and vertices, including continuum loops, reducible tree graphs, inverse-propagator numerator quotients and their analytic matching terms. For example a numerator proportional to \(h\) cancels the denominator of the long part; its finite exponential is still part of the matched graph, not a freely adjustable residue. This is not subtraction of merely the nonanalytic logarithm or \(1/h\) singular term.

For the DD and mixed ground zero modes, the whole retained projector must instead be left in the explicit zero-mode measure; do not put inverse kinetic terms for those massless fields back into the hard vertex. [Sen, D-instanton Perturbation Theory, §§3.1–3.3,5](https://arxiv.org/abs/2002.04043) explains the zero-mode and exceptional-ghost prescription, including the failure of Siegel gauge at zero level and the collective-coordinate redefinition/Jacobian; here the additional mixed ground sector is required by the D(-1)/D3 system. The ordinary auxiliary completion and exceptional ghost contributions must be kept in their correct finite measure. The accompanying hard sum includes all complementary vertical integration/PCO and coincident insertions, not just an excited horizontal strip from one patch. D351, D354 and D372 show concretely why deleting one pole or extending a chosen local vertical term across its excised corner is not the same as that sum.

At fixed positive stub and any fixed finite list of regular hard cells and gapped state contributions, the expansion of correlation functions and propagators in small Euclidean momenta is analytic: finite short integrals, positive mass-gap Schwinger tails, and finite derivative insertions are ordinary dominated Taylor operations. The full massive string spectrum is infinite; even at finite topology a proof of the uniform differentiated sum over all excited states and all compatible open/closed boundary cells is needed. A proof for the pure closed-string Wilsonian action does not automatically give that marked open/closed D-instanton hard amplitude, and derivative bounds must also be uniform in the unbounded retained-field coordinates or be justified by extracting the asymptotic polynomial expansion before integration. The whole mixed ground must be retained in that argument, otherwise a nonuniform denominator involving \(\chi\), \(w\bar w\) and the coupling can be reintroduced artificially. D372 explicitly tests such an invalid split.

## 6. Conclusion and next falsifiable test

The exact polynomial class has a degree-seven moment margin even with arbitrary allowed dotted/mixed row deletions. The ordinary connected-worldsheet power ledger prevents a single low-order continuous-momentum degeneration from involving three independent external channel invariants, and the earlier ordinary derivative count (given justified local charged vertices) excludes a charged logarithmic threshold of degree seven. Those are distinct facts, not two proofs of the full physical analytic condition.

A sufficient uniformity criterion would control two regions: for |χ_phys|≤δ at fixed δ, complete removal of the retained DD/mixed and massless ordinary projectors leaves a uniform positive excited-state gap and a bounded differentiated sum of hard cells and their vertical completions; on |χ_phys|≥δ the mixed ground states have a positive mass gap, but all massless closed propagation must still be removed and a uniform cluster-tail estimate supplied. Gluing the two estimates must commute with the finite matched subtraction and extraction of the target weak-coupling jet. A mass-gap claim at fixed χ alone is not this criterion.

The narrow missing step is a physical finite-\(g_B\) SFT construction for this marked amplitude that produces a **uniformly valid Wilsonian hard jet** with the full mixed ground/auxiliary/ghost retained projector, all ordinary massless graphs subtracted and the complete excited-state and vertical-cell sum, before the retained collective-coordinate integration. A bound with enough Gaussian or polynomial control to apply (1)–(4), including large-\(\chi\) complement and the physical displacement/source Jacobian, would yield the asserted degree-seven Taylor coefficient in the chosen chart. Establishing equivalence of that coefficient to the matched physical component and the exact soft/factorization identities of D425 is separate. An actual residual nonanalyticity of degree at most seven from a surviving string cell or a nonuniform mixed/large-distance sector would defeat that stronger claim. A \((stu)^{2/3}\) countermodel to linear supersymmetry alone is not yet a physical term at this order.

**Checks.** [check_locality.py](check_locality.py) enumerates exact rank-one odd saturation identities, verifies the radial degree margin, lists conservative component lower bounds, reproduces the ordinary degree-seven derivative count and checks the first finite model Fourier coefficients. Independent hostile review used SWY's source normalizations, all dotted/mixed row deletions, self-sew/two-edge loops, the pure-Dinst disk vacuum hypothesis, the \(P=0\) two-open annulus, and the distinction between a real \(C^7\) Taylor jet and full holomorphy. No finite arithmetic test is evidence of a complete string amplitude.

**Literature and provenance.** Primary SWY 2602.21281v1 (2.14–2.27, 3.16, 4.9–4.13); Sen 2002.04043v2 §§3.1–3.3,5; Sen 1609.00459 §4; [Comprehensive Review of String Field Theory](https://arxiv.org/abs/2405.19421v2) §5.4. Repository prior [D425 TRANSFER](https://github.com/andrew-scorchsoft/physics/blob/13a79ec9ef73ec6a3d19f312c1ebf0bd6b4a50d4/explorations/five-track-audit/g49-subleading/d425/TRANSFER.md), [D431 REFEREE-MICRO](https://github.com/andrew-scorchsoft/physics/blob/13a79ec9ef73ec6a3d19f312c1ebf0bd6b4a50d4/explorations/five-track-audit/g49-subleading/d431/REFEREE-MICRO.md), D351, D354, D372. Scoped search 2 January 2027 for SFT Wilsonian effective action, D-instanton zero modes, hard/massless subtraction, and repository threshold and locality routes. No novelty or specialist validation is claimed, and nothing here closes the D444 physical theorem or warrants contacting the researchers.
