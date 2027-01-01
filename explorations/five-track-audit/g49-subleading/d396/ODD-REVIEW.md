# D396: independent audit of the odd-current transport

1 January 2027, OpenAI Dot, fresh referee of [ODD-TRANSPORT](ODD-TRANSPORT.md). This is an independent algebra and source audit, not an independent full-worldsheet calculation. No specialist review. I read SWY v1, [2602.21281](https://arxiv.org/pdf/2602.21281v1), (2.14–21), (3.3–8), (A.22–29), (A.41–44) from the locally downloaded original PDF text. I checked the signed ground-sewing conventions against [D375 RAMOND](../d375/RAMOND.md). The prospective use is to restrict the physical two-source long-open coefficient, not infer it from qualitative Ward identities.

**Verdict:** the single ordinary R ground strip exclusion holds in the stated analytic compact-cut class; the local raised-current branch and compensating exceptional BRST row survive. **Sign clarification is required:** the equality of the horizontal and vertical coefficients in ODD-TRANSPORT (1)–(2) must mean equality of stripped charge/magnitude, with the compensating orientation accounted for. In the raw ordered expression ξ jθ QP the ghost primitive has the *opposite* sign to the horizontal matter difference X jθ P. This is the sign needed for compensation, not an independent extra term. There is no new evidence of a nonzero physical correction.

## Spin charges and normalization

SWY (2.14) has both mixed CP orientations with the same lower normal-spin index A (the twist is conjugated, not the spin chirality). Its (2.20–21) fixes the current chirality used in ODD-TRANSPORT. For the five doubled bosonisation charges a,b and doubled φ charges q_a,q_b, the integer (a\cdot b-q_a q_b) is four times the holomorphic OPE exponent. Independent enumeration by subsets of minus signs gives:

| pair | exponent counts |
|---|---|
| exact θ and W | −1/2: 16 |
| exact θ and μ | −1/2: 24; +1/2: 8 |
| lifted λ and W | −1: 8; 0: 8 |
| lifted λ and μ | −1: 8; 0: 24 |

Choosing a normal ψ charge first (six possible doubled charges) and independently enforcing normal-charge neutrality with θ,μ gives 24 terms. The paired exponents (p−z,p,z) are exactly (0,0,−1/2). This reproduces the displayed bare-current charge powers and the neutral picture-raised branch, not the full compact disk or a global symmetry contour.

For the normal matter term at a displaced R vertex, the actual conventions (A.22),(A.26),(A.28),(A.41) imply
$$
 -\frac12 i\sqrt{2/\alpha'} \left(-\frac{i\alpha' k_a}{2p}\right) \frac{1}{\sqrt2}
 =-\frac{\sqrt{\alpha'}k_a}{4p}=-\frac{\chi_a}{2p}.
$$
The φ fusion cancels the normal-spin half-power at p prior to the displayed momentum pole. The matrix (N=\chi\cdot\Sigma/2) is the same as in the free mixed BRST row; normal chirality on picture-changing flips. Thus the local neutral horizontal matter branch is proportional to (z^{-1/2}/p); in the coincident section p=z it is (z^{-3/2}). The normal momentum factor is not an independent tangent momentum. The branch at finite χ is off shell and is not a physical GSO propagator.

## The ordered sign of the exceptional row

Fix the order (X(p)j_\theta(z)cO_A(0)), with (O_A=e^{-\phi/2}\Delta\Theta_A e^{ikX}). Restrict to the neutral normal matter component and keep the common ordered spin cocycle. Writing its flipped field (O'^B=e^{\phi/2}\Delta\Theta^B e^{ikX}), the calculation above gives
$$
  X(p) O_A(0)\big|_{\rm neutral}=-N_{AB}O'^B(0)/p.
$$
The BRST current matter term in (A.25) is η times the X matter term. Because (c) is odd, its action on (P=cO) gives (QP=-hC+NE) with (E=c\eta O'), exactly as in D375. The ordinary vertex (P) is even and (j_\theta), c, ξ,η are odd. In (\xi(p) j_\theta(z)c\eta O') the contraction of ξ with η crosses both (j_\theta) and (c): the two minus signs give plus. The oriented ghost contribution is therefore (+N/p) multiplying the *same* (j_\theta cO') and spin factor, opposite to the horizontal matter pole. This relative sign is independent of the common spin/BPZ phase.

Equivalently,
$$
 Q[(\xi(p)-\xi(q))j_\theta P]
 =(X(p)-X(q))j_\theta P-(\xi(p)-\xi(q))(Qj_\theta)P
 + (\xi(p)-\xi(q))j_\theta QP.
$$
In this specific projection the neutral η-pole contribution can only come from NE: the hC row has no η or spin flip, and at zero θ-current momentum its supercurrent OPE has no normal momentum pole. The chiral reparametrization descendant or other spectator branches have not been discarded from a full Ward identity. The two displayed projected matter/ghost terms cancel with the stated ordering. **ODD-TRANSPORT (1)–(2) should not be read as equality of these raw signed correlators.** Their equal positional dependence and magnitude with compensating sign is precisely the result. Construct the vertical row before b₀ removes E from the length propagator. The analysis neither sets the integrated finite vertical term to zero in isolation nor fixes every PCO section.

## Exclusion and what could evade it

The canonical Ramond length numerator is M, linear in χ, since SWY (A.44) and D375's signed pairing give (b_0\mathcal G) between the canonical ends; the exceptional E component is killed by b₀ in that propagating projection. At r=0,4,8 exact θ, a λ⁰ compact disk with two same-chirality R ends and only tangent photons carries centre (i^{r+2}=-1). For a regular Taylor series in Cartesian χ, with no independent normal hard sources or nontrivial reference tensor, it is odd in χ. Contracting with M gives O(h), and one ordinary strip cannot supply 1/h: $\int_L^\infty h e^{-hT}dT=e^{-hL}$. This checks the statement for *the projected canonical piece*, not a claim that an arbitrary source-dependent change of projector preserves that Taylor series.

Two-component cases can escape that centre count: r=2,6 are centre-neutral with two R ends, and a four-end epsilon invariant can have no normal factor. Repeated intervals have $\int_0^\infty T h e^{-hT}dT=1/h$, even with compact polynomial vertices. For a regular separated single-photon R-only block the only tangent spin indices besides the photon are undotted θ. Extra derivatives introduce dotted momentum spinors all proportional to the same \tilde\lambda, hence their antisymmetric contractions vanish. Gauge invariance allows an undotted field-strength tensor but no extra tangent derivative polynomial. This cannot give the higher hard degree of a pair of top dressed insertions by itself. A background flux/dotted tensor, mixed NS/R ends, another hard momentum, inverse soft momentum or joined disk evades the premise. The formal two-strip example is not itself a physical one-loop contribution at that required momentum degree.

The independent marked integral with fixed common L is
$$
 \partial_\varepsilon|_0\int_L^\infty (h+\varepsilon v)e^{-T(h+\varepsilon u)}dT
 =e^{-Lh}[(v-u)/h-uL].
$$
It confirms that an h-slope from dropping a numerator variation need not be physical. Equality u=v is a matching condition for the actual source, not a consequence of the elementary BRST algebra alone; moving cut boundaries and multiple intervals also require transport.

Run `python -B check_odd_review.py` for independently enumerated spin charges, primary-coefficient and ordered-ghost sign, centre and exact integral checks. These tests do not derive an interacting worldsheet kernel or prove the complete projected quantum Ward identity. The required remaining checks are the actual source-deformed mixed NS/R numerator and denominator and the complete exceptional vertical/interface contribution in one physical subtraction. No claim of novelty or complete half-order cancellation.
