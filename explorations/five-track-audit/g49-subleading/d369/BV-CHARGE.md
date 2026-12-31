# D369 — the quantum charge after the BV pushforward, and a first closure trace

31 December 2026 · OpenAI Dot, independent of the live D367 D4 calculation. **Exact finite-dimensional BV tests and a conditional physical matching identity; no string coefficient.** Fresh specialist review absent. The candidate half-order proof must establish a reduced quantum observable complex, not just its on-shell or antifield-linear Ward identity.

## 1. Which string theorem is actually available?

- Read Sen, [1508.02481v2](https://arxiv.org/pdf/1508.02481v2), Eqs. (2.31)–(2.34), (4.1)–(4.2), (4.24)–(4.27). A global supersymmetry parameter solves the gauge-stabiliser equation around the corrected 1PI vacuum. Its iterative massive-state part uses the inverse of L0 on the complement of the retained zero modes; the projected residual equation requires vanishing of explicitly paired zero-momentum obstruction states. The physical state Ward identity (4.26) uses such a solved parameter and quantum-renormalised on-shell external legs. This theorem is valuable evidence for *how* to check supersymmetry; it is not a statement that a Wilsonian antifield-linear transformation closes strictly on every instanton collective coordinate or in the fixed source section.
- Moosavian–Sen–Verma, [1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §1, §§4–5, especially (5.1)–(5.5), give the open-closed quantum master equation (QME), including nonseparating sewing and the BV Laplacian over **both** open and closed doubled field/antifield sets. The 1PI action has a classical master equation instead. As MSV stress, quantum action and measure vary together. A proof for the parent theory does not by itself identify the reduced cohomological charge after integrating the heavy sector and dividing by the rigid orbit.
- Sen, [1609.00459](https://arxiv.org/pdf/1609.00459), (3.6), (3.12)–(3.14), explicitly derives the closed-string Wilsonian QME after the massive complement is integrated. Its construction uses a definite restriction of the sewing basis; the retained light fields/antifields themselves need not obey Siegel gauge. Applying it to the D(-1)/D3/bulk splitting needs a compatible regulator, all retained antighost/ghost pairs and an actual prescription for the massless/open-at-coincidence complements. See D356 [RESIDUAL](../d356/RESIDUAL.md).
- Losev–Lysov, [2312.13999](https://arxiv.org/pdf/2312.13999), §§3.4–3.9, Eq. (3.63)–(3.66), explicitly treat the antifield-quadratic closure term as a Koszul problem. They distinguish soluble bivector/polyvector cases from obstructed BV actions, not a universal theorem that all on-shell charges localise. Their §4 example (4.17)–(4.18) integrates an off-shell auxiliary variable to obtain a genuinely quadratic antifield action; their §5 localising cycles require additional hypotheses. This is a close primary source for the proposed D367 repair but does not supply its specific light-complex contraction.

The repo precedents are D312 [QUANTUM-UPDATE](../d312/QUANTUM-UPDATE.md), [QUANTUM-WARD](../d312/QUANTUM-WARD.md), [EXTENDED-BV](../d312/EXTENDED-BV.md), D356 RESIDUAL and D368 [D367-CROSSCHECK](../d368/D367-CROSSCHECK.md). Searches used “BV”, “quantum master”, “supercharge”, “antifield”, “ghost”, “relative Ward”, “localisation”. D312/R773 already shows a trivial canonical transformation can produce a constant quantum λ shift; the test below instead uses a genuine convergent heavy integration from a strictly closed parent. No priority claim.

## 2. Exact pushforward formula and first source-labelled correction

Use an Euclidean convention with an explicit loop parameter g:

    1/2 (S,S) − g ΔS = 0,       d_S O = (S,O) − g ΔO.

The conventional signs can be reversed together under MSV's action convention. Work in a split Darboux chart with product measure, and suppose the regulator and heavy BV Lagrangian have no unaccounted boundary. Then

    exp(−S_L/g) = ∫_H exp(−S/g),
    O_L exp(−S_L/g) = ∫_H O exp(−S/g).

These identities preserve the QME and the quantum differential of observables by BV Stokes: for even S, Δ exp(−S/g)=0, and d_S O multiplied by the density is −g times Δ(O exp(−S/g)). Thus (d_S O)_L = d_{S_L}(O_L). This is a statement about the **complete** semidensity and source representative. If O depends on antifields, its effective representative must retain them until after differentiation; ΔO_L may survive at antifield zero even when O_L's antifield-zero value alone looks uncorrected.

For a constant commuting ghost u for a selected odd symmetry with gauge closure included, temporarily write S(u)=S+u G+u² H/2+… . If the relevant reduced extended master action exists in this chart and the other rigid ghost contributions are accounted for, differentiating the logarithm of the heavy integral gives the exact conditional expectation identities

    G_L = <G>_H,
    H_L = <H>_H − ( <G²>_H − <G>_H² )/g.               (1)

In particular a strict parent H=0 is not a proof that H_L=0. Even an ordinary tree heavy contraction of the two marked G's has covariance of order g, so it induces a *tree* quadratic antifield coefficient after the 1/g in (1). The higher cumulants can produce yet higher antifield terms. At a fixed F the first derivative in a flux source in a common chart obeys

    ∂_F G_L = <∂_F G>_H − cov_H(G,∂_F S)/g.           (2)

The last term is a connected, marked source contact, not a free choice of charge normalisation. A change of physical coordinates, cutoff or source section needs its own transport term in (2). In the quantum differential the physically pushed observable d_S ζ is d_{S_L} ζ_L, not the expression obtained by discarding ζ_L's antifield-dependent pieces and keeping only its ordinary component. Therefore the proposed distributional identity (D−F)ρ=0 is retained under a full master-action+observable pushforward **if** this physical insertion is the matched (D−F) representative. The equality itself is a separate test from constituent field transformations.

## 3. Exact countertest of a strict parent implying a strict effective charge

Take two even light variables x, two odd light variables ψ, one heavy even y and a real Gaussian heavy action y²/2 (variance g). We do not integrate the light fields in this algebraic countertest. At fixed y define

    Q_y x=A(y)ψ,   Q_y ψ=B(y)x,   Q_y y=0,
    A(y)=[[1,y],[y,y²]], B(y)=[[y²,−y],[−y,1]].

B is adj(A) and det A=0; AB=BA=0 exactly. The parent charge is strictly nilpotent and measure preserving in the flat coordinates. A canonical generator for the displayed coordinates is G=x*·Aψ−ψ*·Bx with the BV sign convention in check_bv_charge.py. There is no heavy antifield in G. It satisfies ΔG=0 and (G,G)=0 identically. The heavy Gauss integral on y*=0 is convergent. The pushed linear coefficient G_L has matrices

    <A>=diag(1,g),  <B>=diag(g,1),  Q_L²=g I.

So even a strictly closed divergence-free parent produces a non-nilpotent antifield-linear charge. The effective H_L=−var(G)/g from (1) is nonzero, and its tree part is already nonzero. Expanding G=G_0+yG_1+y²G_2 gives H_L=−G_1²−2g G_2² exactly. The effective QME at u² holds because g ΔH_L=(G_L,G_L): using the product identity for even G, Δ(G²)=2GΔG+(G,G), the parent expectation Δ<G²> vanishes but Δ<G>² does not. The script performs the BV Laplacian and all Grassmann signs explicitly and verifies both identities. This is a finite heavy-integration theorem test, not a model of massive string couplings or their quantum error. It demonstrates why absence of higher-antifield terms in the ancestor cannot replace an actual reduced-charge check.

## 4. Hostile test of the live D367 homological perturbation sketch

Read only the D367 branch commit 26efbb00, ATTACK.md §2. The sketch proposes s₀=Q+terms lowering antifield number, a field-pair homotopy N⁻¹K, and a terminating perturbation series, hence all weight-two deformations s₀-exact plus functions of F,g.

There are three independent gaps in that inference as stated.

1. For a BV master action S = S_(0)+S_(1)+S_(2)+… graded by *field* antifield count, bracket with S_(k) changes that count by k−1 (where one differentiates a field and its antifield). Bracket with S_(0) lowers; S_(1) preserves; S_(2) **raises**. Quantum Δ lowers by one on such factors. A quadratic antifield term is thus not an antifield-lowering perturbation. The exact Gaussian pushforward above generates such a tree term. If all such terms happen to be higher physical weight, a separate physical-weight filtration may truncate at first relative half-order; this needs grading for *both* the actual reduced S and the proposed homotopy. An antifield filtration alone is not that proof.

2. The equivariant charge on gauge-invariant **fields** need not square to zero on the naïve gauge-invariant antifield algebra. For one charged pair x,ψ and a dynamical Cartan modulus φ, take Qx=ψ, Qψ=φx, Qφ=0. Its canonical lift has G=x*ψ−ψ*φx and (G,G)/2=φ M, where M=−x*x−ψ*ψ generates the gauge rotation. The antifield φ* is gauge neutral: (M,φ*)=0. Nevertheless Q²φ*=(φ M,φ*)=M≠0, since differentiating the field-dependent gauge parameter contributes. This is an exact polynomial obstruction, also present with a conjugate charged pair (M then the sum of signed charge terms). Terms strictly lowering antifield number cannot cancel this leading same-degree square. In a full Weil/BRST extension one may introduce the odd gauge ghost c and take sx=ψ+cx, sψ=φx+cψ, sc=−φ, sφ=0. This squares to zero on fields, but φ=s(−c) now represents zero in the *unrestricted* cohomology, whereas Cartan/basic cohomology is the relevant candidate for the flux integral with the prescribed rigid quotient. One cannot simply remove the ordinary gauge sector while retaining φ* and assert the field homotopy controls that quotient. The script checks both the nonzero cotangent square and the nilpotent Weil field completion explicitly.

3. Even for a strict leading BV differential and a genuine contracting homotopy, a homological perturbation argument requires the contraction of the **full** ghost/antifield complex. A field-only degree operator N counts no antifields, and cannot prove acyclicity on that kernel. With a genuine contraction (i,p,h) and a nilpotent filtration-lowering δ, HPL gives the transferred differential pδ(1+hδ)^−1 i, which must be evaluated on the surviving fields, antifields and relative gauge ghosts. It does not assert that only F,g survive. For the QME the first deformation is d_S-closed; replacing d_S by a classical derivation drops precisely the quantum measure term at issue. A repaired argument might use a strict full leading BV model retaining the triplet, the correct Weil or relative/basic complex, and physical-weight filtration including the ghost insertions. It must prove the actual transported string action/observable lies in that model and check the transferred differential.

No failure of a *correctly constructed* BV localization principle is claimed. The obstruction is to the proposed simple deduction that on-shell closure plus field pairing automatically suffices here.

## 5. The low-weight physical test: a trace of a tree marked antifield vertex

Use the engineering weights of D312/D367 at charge one:

    [w]=[χ]=1, [μ]=[λ]=3/2, [D]=[F]=2, [g]=4, [Q]=1/2.

For the lifted canonical pairs with ghost u of weight −1/2, choose the standard complementary antifield weight [φ*]=4−[φ] so the leading tree action S_0 carries weight 4, its charge G_0 weight 9/2 and H_0 weight 5. The physical expansion is g times positive-loop vertices; the next local first half-order adds weight 2. Quantum gΔ has weight zero in these assignments. These grades are for the canonical lifted fields; external ordinary/bulk matching terms must be included with their own physical normalisations.

Extract the u and u² coefficients of the full extended QME (with other ghost terms handled in the relative gauge algebra):

    (S,G)−gΔG=0,
    (S,H)−gΔH=−(G,G).                                  (3)

With S=S_0+gS_1, G=G_0+gG_1 and H=H_0+gH_1 at the relevant grades, the one-loop coefficient of the second equation is

    2(G_0,G_1)=ΔH_0−(S_0,H_1)−(S_1,H_0).               (4)

Here additional ordinary gauge/rigid closure generators are to be kept until projection, and the external antifield terms give additional contributions if the calculation is restricted to a non-BV source section. Equation (4) is the exact test of the retained master action, not a claim those extra contributions vanish.

At the BPS reference origin at zero flux, suppose all relevant classical and quantum tadpoles through this grade vanish in the same matched chart. Then the equations-of-motion contraction terms in (4) cannot generate an antifield-linear shift of a neutral scalar there. The leading GG ([hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011), Eqs. (3.15)–(3.16), (4.25)–(4.28)) relative transverse scalar transforms by a linear relative λ–ordinary-gaugino combination, and only a constant shift of this relative fermion can occur as a genuine analytic loop deformation at this half-order: the bosonic target weight is 1+1/2+2 < 4, whereas the fermionic target weight 3/2+1/2+2=4 allows the field-independent g term. Charged μ cannot shift by a neutral parameter. GG's explicit relative superfield is a reminder that the ordinary gaugino source antifield must be retained, not frozen before the bracket. The Q variation of the relative scalar at the origin from a possible constant shift of relative λ is proportional to the bilinear of two commuting preserved parameters. For a chosen rank-two ghost ξ_(dotα,A), its bivector ε_dot ξ_A ξ_B is nonzero (the script checks representative rank-one and rank-two examples); for a rank-one ghost it vanishes and the single-charge test alone cannot exclude the shift. The rank-two diagnostic, or the full pair of independent preserved charges, detects it.

Consequently the candidate obstruction can be read directly from the coefficient of the neutral relative scalar antifield in ΔH_0 of (4), after subtraction of ordinary-source/closure partners. In the strictly matched zero-tadpole chart it is twice the commutator of the leading and loop charges there. If this trace vanishes in that chart, the covariant constant relative λ shift is excluded with the rank-two test. If it is nonzero, it is not automatically an anomaly or a new physical density coefficient; it may be a quantum canonical-trivial term, as D312/R773 showed. It must be matched together with the ordinary antifield and the pushed source representative.

The first unknown *tree* lifted-vertex coefficient to compute is particularly small: since [χ*]=3, each monomial χ* z* z has weight 3+(4−[z])+[z]=7, exactly the first correction to the weight-five H_0. These are the terms contributing a field-independent coefficient of χ* in the retained ΔH_0. The lower weight-five H_0 cannot give that coefficient without negative powers of fields. In a canonical local polynomial BV calculation this selects the quadratic-antifield, **linear-field** part marked by two rigid SUSY ghosts, summed over the retained z,z* contraction. The tree *effective* coefficient includes massive tree sewing and the covariance term in (1), not only a bare elementary disk; the ordinary and doubled retained pairs and exceptional quotient must be matched as in MSV. A disk with two closed SUSY ghost insertions, two open antifields (ghost number 2 each) and one open field (ghost number 1) is not excluded by the elementary ghost number sum: 7 minus four b-ghost moduli gives 3. This is only a count, not a nonzero string matrix element. The required picture-changing, Chan–Paton sectors, RR/NS partners and actual BRST pairing must still be computed.

An exact symmetry/counting stress test of this trace is the formal term
```
(ε_dot ξ_A ξ_B χ*^(AB)) Σ_i (w_i* w_i + barw_i* barw_i).
```
The two commuting ghosts form a nonzero antisymmetric R-symmetry bivector for rank two, contracted with the relative scalar antifield; the two antifield factors are odd, so the coefficient is even, and the summed field–antifield factor is gauge neutral. With the rigid ghost weights suppressed in the coefficient, its engineering weight is 7. In independent complex field coordinates, the BV trace on the four charged variables gives four times the scalar-antifield bivector (up to the common overall BV sign). This is a symmetry-allowed formal monomial, not a stand-alone master-action deformation or a computed disk; the QME requires its companions. In fact this is just the type of quadratic-antifield closure partner produced by the tree bracket of the D312/R773 trivial-symmetry canonical generator with the leading charge. Its existence is why a trace check in a fixed matched BV chart is needed, rather than another rotation or Chan–Paton selection argument.

If the trace test fixed the loop charge and the full classical weight-six BPS source/metric matching of D312 were independently available, the residual analytic neutral density at weight two is a combination of barw w and χ². Homogeneous Q closure in that chart would give two independent odd structures (wμ and χλ) and force both coefficients zero. This is a conditional sufficiency statement for an analytic *local* class, not elimination of nonuniform large separation, boundary or physical marked-source contributions. A bare zero of the separated leading vacuum Ward identity does not evaluate the trace in (4).

## Reproduction and open decision

Run `python -B check_bv_charge.py` (SymPy). It proves the exact Gaussian quantum compensation and Cartan-lift obstruction in finite algebra, plus a rank-two closure check. The remaining physical task is explicit: construct the extended relative/ordinary SUSY ghost and complete source, compute or eliminate the weight-seven two-ghost/χ* z* z effective disk trace in a common quantum BV chart including the rigid gauge quotient, and verify the correct relative-basic contraction and contour for the pushed physical flux observable. None of these string traces has been evaluated here. No physical c_half, anomaly, full off-shell representative or nonrenormalization theorem established.
