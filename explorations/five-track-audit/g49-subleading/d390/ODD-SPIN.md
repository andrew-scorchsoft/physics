# D390: does Sen's odd-spin dilaton term reach the D(-1)/D3 annuli?

1 January 2027. Claude Opus 5.6. No specialist has checked this. Script: `check_odd_spin.py`. It feeds the single-mark and two-mark terms in
E_avg=[Q₁√y] (A_dd−A_d−y²F_yy).

**Verdict.** No, not in flat space at the target order. In the spin structure that has βγ zero modes, every NS-leg annulus that matters vanishes
identically, before any Euler counting. That covers zero, one or two dilaton marks, any w or w† legs, χ, and D3 photons or constant F. Its
contribution to A_d, A_dd and E_avg is 0. This does not settle E_avg or c_half, because the even-spin and exceptional pieces are untouched.

D385 [CLOSED-DILATON](../d385/CLOSED-DILATON.md) §3 had this for one ghost mark and two w legs, by counting fermions. That count **fails**
at two marks plus w†w, where six picture changers can supply six ψ. The argument below does not use it.

## 1. What Sen's effect needs

Equation numbers are those of Sen 2607.12031v2. On the odd-odd torus the matter path integral is the Witten index χ (2.10). The ghost correlator (2.11) has a double pole when
no φ charge is inserted, because of the βγ zero modes. Euler counting then reads 0×∞. The direct computation is finite:

| Ingredient | In the torus one-point function |
|---|---|
| Matter zero modes | ten per chirality, already absorbed by curvature, giving χ≠0 |
| βγ zero modes | absorbed by e^(2φ̄)∂̄η̄ from X̄ and ∂̄ξ̄e^(−2φ̄) in V_D (2.2) |
| PCO count | one X and one X̄ for the (−1,−1) mark; matter T_F terms not used |
| Bulk integrand | zero by separate left and right ghost number, after (2.18) |
| Vertical term | at \|τ\|=1 the R contour jumps from a-cycle to b-cycle; X→ξ−ξ′ (3.3) |
| Value | I₂−I₁=i/(τη³), I₃=−1/(πη̄³) (3.8–9); each half ∓χ/48, total ∓χ/24 (3.11) |

I recomputed the integrals numerically and they agree. The signs are Sen's, and he says two of them are not fully settled. The term is
**linear in the matter index**. Zero modes of βγ alone give nothing.

## 2. Transfer to the annulus

T_F=ψ·∂X is single valued relative to βγ, and the transverse X^i are Dirichlet on every segment. So ψ^i always has the periodicity of βγ. With NS
legs only, a βγ zero mode **always** comes with every DD fermion zero mode.

| Open channel | D(-1)–D(-1) | D(-1)–D3: six DD | D(-1)–D3: four ND | βγ modes | Closed channel |
|---|---|---|---|---|---|
| R, with (−1)^F | 10 | 6 | 0 | yes | RR, with (−1)^F |
| NS, with (−1)^F | 0 | 0 | 4 | no | RR, no (−1)^F |
| R, no (−1)^F | 0 | 0 | 0 | no | NSNS, with (−1)^F |
| NS, no (−1)^F | 0 | 0 | 0 | no | NSNS |

w legs carry only ND twists and SO(4) spin fields. They cut the ψ^μ but leave all six ψ^i and βγ periodic. The second row can be nonzero (F∧F̃, or w†σw with F). It has
no βγ zero modes, so it is an ordinary even-type sector with no 0×∞. It belongs to the regular ledger in [DILATON-MARKS](DILATON-MARKS.md).

**Reflection lemma (PROVED, as free-field CFT).** Take an annulus with no Ramond legs whose DD data (χ, transverse momenta, screens, D3 scalar
gradients) span fewer than six directions. Then its βγ-odd part vanishes, pointwise in the moduli and the PCO positions.

*Proof.* Choose a DD direction i orthogonal to all the data, and centre it on the branes. Flip X^i and ψ^i.
This preserves the action, the boundary conditions, T_F, every PCO term, V_D, ∂ξ insertions, w, χ and the photon vertices. ψ^i has exactly one
zero mode, so its Berezin measure changes sign. The correlator equals minus itself. In operator form, U=Γ_*Γ^i on the R ground states, times (−1)^(N_i)
and ghost parity, commutes with the insertions and anticommutes with (−1)^F. At separated insertions off the ghost theta zeros the ghost
factor is finite (checked on (2.13)). So the product is zero, not 0×∞. ∎

Consequences:

- **Vertical terms vanish too.** A vertical step replaces a PCO by a ξ difference, which is reflection even. All collars and contours carry the same zero factor.
- **Projected chains vanish.** U commutes with L₀, so the zero holds level by level, including after light modes are removed. There is no edge remainder at long
  strip, long tube or open-separating seams, if the projectors and local coordinates are SO(6) covariant.
- **Explicit correlator for two marks plus w†w.** The six-PCO term is ε_{i₁…i₆}⟨∂X^{i₁}…∂X^{i₆}⟩. Contractions are δ^{ij} and drop out. What is left is the
  determinant of the six classical vectors. With χ alone this has rank 1, so it is zero.
- **Finite soft momentum.** Two NSNS dilatons in mutual screens plus χ give at most three transverse vectors. Still zero.
- **D(-1)–D(-1).** The same proof needs ten vectors.

**Not covered:** RR (axion) marks, whose closed spin fields are not reflection even. They need their own argument.

## 3. Retained fermion pairs

Ramond legs mix the spin structures, so the lemma does not apply to every term. Take the μ̄μχ annulus with one PCO. The ghost factor cancels one ψ^i determinant exactly, leaving

    ϑ_δ(z/2)² × (ND determinant)²,      z = z₁−z₂.

- Inner boundary D(-1): the odd term is ϑ₁(0)²ϑ₁(z/2)²=0. Four ψ^μ zero modes are unsaturated.
- Inner boundary D3: the odd term is ϑ₄(0)²ϑ₁(z/2)², which is **finite and nonzero**. The even terms sum to the same magnitude, since
  ϑ₂(0)²ϑ₃(x)²−ϑ₃(0)²ϑ₂(x)²=ϑ₄(0)²ϑ₁(x)². So the total is zero or double, depending on the relative chirality. I expect zero for the supersymmetric choice, but I did not fix the sign.

This is the only kind of nonzero βγ-odd candidate I found. The unmarked term is already finite there, so Sen's 0×∞ is absent. I have not
computed its marked PCO chain.

**Order.** An annulus of collective weight W scales as g_B^(W/4), with w, χ of weight 1, μ, λ of weight 3/2, and E, J of weight 2 ([D386 SOURCE-CENSUS](../d386/SOURCE-CENSUS.md) §2). The
target needs W=2. The neutral candidates are w†w, χ², and single E or J. The last two vanish alone as SO(4) triplets. Every retained pair has W≥3, and μ̄μχ
has W=4, relative order g_B. So its effect on the √g_B part of A_d, A_dd and E_avg is zero by power counting, absent an inverse-mass enhancement.

The exact θ modes have weight 0, so power counting does not remove θ legs. Here I rely on the broken-supertranslation Ward identity to move them onto D3 legs.
That step is CONDITIONAL: intermediate D3 photinos are outside the lemma.

## 4. Effect on the target

| βγ-odd annulus | Value | δA_d, δA_dd, δE_avg |
|---|---|---|
| 0, 1 or 2 marks, no legs | 0 | 0 |
| same with w†w or χ² | 0 | 0 |
| same with photons or constant F | 0 | 0 |
| μ̄μχ, inner D3 | finite, nonzero | 0 at √g_B |
| θ legs | reduced by Ward identity | 0, CONDITIONAL |

## 5. The one-mark annulus without Euler counting

Here the physical matter vertex is used at fixed t, mark position, and χ.

- **βγ-odd:** zero by the lemma. Agmon et al 2205.00609 (2.78) include ν=1 in the formal expression ϑ₁(0)⁴. Their attached (0,0) chart sits exactly on ϑ₁(0)⁵/ϑ₁(0). Separating the
  PCOs gives finite times zero. A small SO(6) twist ε gives O(ε²). Both confirm their zero.
- **Even, ∂X∂̄X term:** the spin sum factors out. It is ϑ₃⁴−ϑ₄⁴−ϑ₂⁴=0 for D(-1)–D(-1), and ϑ₃²ϑ₂²−ϑ₂²ϑ₃²=0 for D(-1)–D3. In the second case the NS(−1)^F
  term vanishes by its four ND modes. Equivalently, the annulus vanishes for every constant diagonal metric, so its metric derivative vanishes.
- **Even, fermion terms:** for D(-1)–D(-1) these vanish by p²=0 and transversality (Agmon, after (2.76)). For D(-1)–D3 the DD bilinear has a nonzero spin sum of magnitude
  π²ϑ₂²ϑ₃²ϑ₄⁴, independent of the mark position, times O(p²). It has no 1/u pole, so at fixed χ≠0 there is no compensating 1/p². It vanishes as p→0. Its size is a real
  warning: the zero holds only when p→0 is taken before χ→0.

So the ordinary one-mark annulus vanishes in both systems (PROVED at fixed t and χ≠0 in the analytic-momentum chart; κ¹ exchange is a separate diagram). The
step used for the measure in DILATON-MARKS gets no odd-spin correction.

## 6. What would switch it on

| Background | βγ-odd result |
|---|---|
| Constant F on the D3 | 0. F rotates ψ^μ only; it has no SO(6) index |
| ALE along the D3 | 0. The six transverse directions stay flat |
| ALE transverse to the D3 | 0 if at least one flat transverse direction is orthogonal to χ |
| Tilted D3, constant ∂_μφ^i | 0. At most four gradients plus χ, five vectors |
| Transverse Calabi–Yau threefold, e.g. C³/Z₃ fractional branes | Allowed. The twisted index has magnitude \|∏2sin πv\|=3√3 |
| Parity-odd three-form flux, e.g. G₃∧Ḡ₃ in six dimensions | Allowed by symmetry, not computed |

The annulus version need not have Sen's coefficient. Doubling joins the two ghost numbers, so his reason for a zero bulk integrand fails.

## Strongest objection

The lemma is about covariant NS-leg chains. The charge-one amplitude needs its θ modes saturated. I moved them by a Ward identity rather than computing
mixed-Ramond annuli with PCO transfer. A seam that breaks SO(6) covariance or an enhanced Ramond seam would escape the argument.

## Best next calculation

Nothing more on odd spin in flat space. The live numbers are still even spin: j₁ and j₂ on the pure D(-1) disk. If someone wants the effect itself, compute the
one-mark D(-1)–D3 annulus at C³/Z₃, where the index is nonzero.
