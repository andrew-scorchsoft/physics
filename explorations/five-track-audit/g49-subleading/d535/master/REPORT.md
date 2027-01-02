# D535, task 4: the master-equation side of the massive Ramond row

2 January 2027. Claude sub-agent. No specialist has checked this, and no second agent has refereed it. The finite algebra is exact over the rationals (integer generators, differential lifted from p = 2^61−1 with the height bound asserted). That every closed cochain is exact is taken from D502/D520.

**Feeds:** whether the four-open disk of D503/D531 can test the first physical premise of D502 (section 7).

## 1. Short answers

1. Everything in A (row γ c c\* μW̄) and Ā (row γ c c\* μ̄W) is two numbers, g1 and g2. A = −g1 + g2, Ā = −g1 − g2 in the monomial order of section 2. **PROVED.**
2. g2 is odd under the worldsheet twist Ω(−1)^{F_L}. If the string vertices are twist symmetric, g2 = 0 and A = Ā = −g1. **PROVED** given that symmetry.
3. g1 is the charge rate of a string ending on a second brane, which D480 and D534 have computed: g1 = −8P(3) = 5.505385644494 in units u/C_D relative to the leading gauge law. So the complete row has a fixed target. **PROVED** in the algebra, conditional on D502 hypothesis 1–2 for the strings and on the D480 value.
4. The complete row cannot depend on the filling radius R. **PROVED** in the light algebra; the step "a change of section is a canonical map" is proved below for this disk, with its conditions.
5. The complete row can depend on the lower stub α, through one generator only, c\*c W̄W. The relations of section 2 do not.
6. The "upper [Λ,W;B_R] × lower four-open" cell computed in D531 is 3 of 63 top-dimensional cells for each cyclic word. Its value alone tests nothing.

## 2. Relations (`check_relations.py`, `check_eliminated.py`)

Functionals are coefficients of explicit ordered monomials in the engine of D502. N = w₀w̄₁ − w₁w̄₀.

| name | monomial | value on a general solution |
|---|---|---|
| A | c\* c γ₀₀ μ₀ w̄₁ | −g1 + g2 |
| Ā | c\* c γ₁₀ μ̄₀ w₀ | −g1 − g2 |
| X (all-active gauge row) | w\*₀ c w₀ w₀ w̄₁ | g1 + g3 |
| F (photon row) | w\*₀ c F₀₀ w₁ | −4 g3 |
| L | λ\*₁₀ w\*₀ c w₀ γ₁₀ | g2 − g3 |
| H | χ\*₀₁ c\* c γ₀₂ γ₁₃ | 2 g2 |

g1, g2, g3 are the coefficients of the generators c\*c W̄W, c\*c γλ\*, D\*w\*cw.

| relation | extra rows needed |
|---|---|
| Ā − A = −H | 1, the minimum possible |
| Ā + A = −2X − ½F | 2, the minimum possible |
| Ā = −X − L | 2, the minimum possible; no flux, no closed-string pair |
| A = X̄ − L̄ (conjugate rows) | 2 |
| Ā = −X − ¼F − ½H | 3 |

An exhaustive search over all pairs of contents gives the full list of minimal relations. A alone and Ā alone each have exactly three pairs: (X, L), and the same with w\*…w replaced by μ\*cμ W̄W with λ\*μ\*cμγ, or by the conjugate. No single row fixes A, Ā or A+Ā. Three single rows fix Ā−A: H, and the two rows λ\*μ\*cμγ, λ\*μ̄\*cμ̄γ.

**After eliminating D**, which is what disks with physical legs measure, the same relations hold with the same coefficients. But F then reads the trivial symmetry c w\*w̄\* instead of g3, and X = g1 − ¼F. Both changes cancel in Ā + A.

**The flux multiplet does not spoil them.** Terms from s ψ = Fγ always carry both an F and a γ. X, A, Ā, L, H have no F and the photon row has no γ. So no relation changes when the D3 gaugino is a source and the one-boundary rule is imposed.

**What each row costs** (`check_cells.py`):

| row | opens | closed Λ | CP words | moduli | PCOs | planar cells per word |
|---|---|---|---|---|---|---|
| A, Ā | 4 | 1 | 2 | 3 | 3 | 63 |
| X | 5 | 0 | 2 | 2 | 3 | 11 |
| F | 4 | 0 | 1 | 1 | 2 | 3 |
| L | 4 | 1 | 2 | 3 | 3 | 63 |
| λ\*μ\*cμγ | 4 | 1 | 2 | 3 | 2 | 63 |
| H | 3 | 2 | 2 | 4 | 4 | has a closed channel too |

## 3. The live D534 row

The relation X = g1 − ¼F needs three inputs: F (D529: −2 log α times the mass matrix), the SWY quartic u²/(16C_D), and g1. `check_spectator_rate.py` shows that the singlet rate of a charged spectator at coincidence is exactly g1: none of the 80 spectator generators moves it. So the algebra requires

    X(α) = s(α) − ¼ log α,   s = parallel spectator rate = −8P(α)   (units u/C_D).

At α = 3 this is 5.230732572327. I derived this formula before opening the D534 text. Its branch (`7553ccfd`, read only, unmerged) reports −8P − ¼ log 3, the same number. D534 found the agreement independently by removing the mass companion. What the algebra adds is that this equality is *required*, and that the same number fixes A and Ā.

It tests closure at γ = 0 only. It says nothing yet about the supersymmetry part of the master equation. **NUMERICAL/exact in D534; the implication is PROVED.**

D534 also withdraws the old neutral-spectator fit c = s of D506. Nothing here uses it.

## 4. What the D531 cell is

Cells for one cyclic word, all with three moduli and three PCOs including one X₀ per Ramond propagator:

| cells | number |
|---|---|
| elementary [Λ; W μ̄ Y D] | 1 |
| upper [Λ,a,b;B] × one cubic | 4 |
| upper [Λ,W;B] × lower four-open (**D503/D531**) | 3 |
| the same with μ̄, Y or D in the upper disk | 9 |
| upper [Λ;B₁,B₂] × two cubics | 2 |
| pure upper [Λ;B] × lower five-open trees | 44 |
| total | 63 |

The three D531 cells are its left, compact and right pieces. D503's J_eff also includes the pure upper disks sewn to a cubic with W. That adds 6 of the 44, so "J_eff × lower" is 9 of 63. The remaining 54 per word, including the elementary three-modulus disk, have never been evaluated. Every propagator carries 1 − P₀, and cells where a light state would propagate are separate products of light vertices.

## 5. Dependence on R and α

**Setting.** Let Ω be the MSV form on the disk with Λ inserted, Q_BΛ = 0. The main identity (MSV `emainsup`) is the statement ∫_R Ω(Q_B·) = ∫_{∂R} Ω, with ∂R the s = 0 sewing ends. MSV say that different choices of section should be related by field redefinitions, and that they have "not attempted to give a complete proof". So we derive what we need.

**Lemma 1 (upper disk).** Two sections of [Λ,W;·] with the same sewing ends bound a 2-chain T in the space of coordinates and PCO data. Set U[Λ;A,B] = ∫_T Ω. Then the change of [Λ;A,B] is, up to one sign, U with Q_B on A or B. For on-shell W this is δJ = −Q_B δK with |δK⟩ = U[Λ;W,·]. For D503's filling, δK = K_{R'} − K_R. **PROVED** (Stokes; the ends are fixed because the pure-node collars do not involve R).

**Lemma 2 (tree).** The full section of the four-open disk with one Λ is a chain covering the whole moduli space. Changing R changes it by a boundary ∂T₄, apart from s = ∞ ends where a light state propagates. All external states are closed, so the bulk change is zero. The s = ∞ ends give the product terms {S₄,U_eff}, where U_eff is the light projection of U with trees attached. **PROVED** given that massive propagators give convergent s integrals and that the light space is exactly the D502 field list. This is the same condition as D502 hypothesis 2.

**Theorem.** U_eff has at least one γ. The mixed upper disk has both a D(−1) and a D3 edge, so U_eff has at least two mixed strings (one-boundary rule). There is no generator of this type at weights 1 to 5½, and exactly 24 at weight six. None of them moves A, Ā, X, F, L or H (`check_chart_dependence.py`). Hence the complete row does not depend on R. **PROVED** under the conditions of Lemma 2. The claim in the brief, "the R-dependence of the D531 numbers must cancel against the elementary/contact cells plus b-less contacts", is right, with one sharpening below.

*Sharpening.* δK has no c, so b₀δK = 0, and it starts at level two, so P₀δK = 0. With {Q_B, b₀/L₀} = 1 on δK, and up to one common sign σ,

    δ_R(D531 cell) = σ L4[X₀ δK],   with no b-less term at all.

It must be cancelled by gluing U, without a propagator, to the same lower functional L4. That gluing is part of the change of the cells with one fewer propagator: elementary five-leg, [Λ,W,μ̄;·], [Λ,Y,D;·] and so on.

- **Tautology:** this cancellation. Both sides are the same integral L4[X₀δK] with opposite boundary orientation. Seeing it work checks bookkeeping, not physics. The movement of word1 − word2 from 0.00689 i at R = 0.4 to 0.0222 i at R = 0.6 is of this kind.
- **Real test:** the R-independent remainder, meaning all 63 cells in both words, against −g1.

**Lower stub α.** Here U comes from open-string disks with no Λ. Among 38 γ-free mixed generators, c\*c W̄W is the only one that moves A or Ā. The generator c\*c γλ\* has γ and no mixed string, so it needs a change of the *pure* upper section, and the twist forbids it when that section is symmetric. So A and Ā move together under α, by −δg1, and X moves with them. **PROVED** in the algebra. With g1 = s the α-dependence is A(α) = Ā(α) = 8P(α). Weight four has one generator that leaves S₄ fixed; it is itself exact and changes S₆ by an exact term.

The R-blind list is a theorem about A, Ā and the rows of section 2. Seventy-seven other contents can depend on R, for example w\*μ̄w²γ.

## 6. The b-less contacts

Take U_eff = c\* (γμ̄)w, all index contractions. Its contribution to the row γ c c\* μ̄W has exactly two terms:

| contraction | value |
|---|---|
| c rotates w (through w\*cw) | +1 |
| c rotates μ̄ (through μ̄\*cμ̄) | −1 |
| c\* (through c\*γγχ), c, everything else | 0 |
| sum | **0** |

The conjugate generator behaves the same way. **PROVED.** There is no c\*cc term because the gauge group is U(1).

Consequences for D531, each **PROVED as algebra; the matching to its sewn pieces is DERIVED, not computed**:

- *Left neck.* The b-less contact [D,Y,Y_node] × parent[node,H,μ̄] occurs in word1 and word2 with the same parent and with daughters that differ only by the order of D and Y. That is the absent c\*cc coupling, so the two words cancel in word1 − word2. The number −1.7263×10⁻⁷ i of D531 section 6 should therefore drop out of the signed row. The equal 1/r poles M_K/(4α) in the two words are the same fact for K.
- *Right neck.* In word2, where Y sits next to μ̄, there is a b-less contact [Y,μ̄,μ̄\*] × parent[D,H,μ̄]. D531 did not list it. It does not cancel inside the D531 cells. Its partner is [Y,W,W\*] sewn to [Λ,W,D,μ̄], in the cells where Y meets W before Λ does.
- In word1 the right neck has no light partner: there is no c\*μ̄φ cubic of weight four.

So b-less contacts do not close on the D531 cells alone. Requiring them to do so would be an error.

## 7. What agreement would and would not show

| D502 hypothesis | effect of the complete A or Ā agreeing with −g1 |
|---|---|
| 1, master equation | tested at one row, linear in γ, linear in c, disk order, at coincidence. Not proved in general |
| 2, locality | tested only as far as no 1/L₀ or log survives in this row |
| 3, gauge period (H2) | **not tested.** g1 is the coefficient of a change of variables. Agreement fixes its size and not whether trivial symmetries leave the divided integral alone |
| 4, sources | not tested; there is no flux in Ā = −X − L |
| 5, amplitude from constant flux | not tested |
| 6, uniform integration | not tested |

c_half does not depend on g1 in any case: the response to c\*c W̄W cancels against the gauge volume. So agreement supports a premise and adds no evidence about a nonzero c_half.

**A genuine contradiction** would be one of these, each for a complete row (63 cells, both words, one chart):

- with twist-symmetric vertices at α = 3, A or Ā different from −5.505385644494 in units (1/C_D) c\*c s_γN, where s_γN is normalised by the leading w\*γμ vertex;
- A ≠ Ā with twist-symmetric vertices, or a complete value that moves with R;
- Ā + X + L ≠ 0 in any one chart, symmetric or not.

A number from the D531 cell alone, zero or not, is never a contradiction. Nor is R-dependence of a partial sum.

**Smallest decisive test.** At γ = 0 it is done, in D534. For the raised Ramond source there is nothing smaller than the complete Ā at one α, compared with 8P(α). The theorem allows any convenient mixed upper section, so choose one that makes the elementary disk simple, and choose reflection-symmetric pure disks so that g2 = 0 and the row H is not needed. If that is too much, compute the word2 right-neck contact and its partner from section 6. That is a true sign and normalisation check with no free constant, but only of the product structure.

## 8. What failed

- **Reading F as g3 after D is eliminated: FALSE.** On shell D\*w\*cw has no effect and F reads c w\*w̄\*. The relation survives because X shifts as well.
- **Using a neutral spectator as another readout of g1.** My first version decoupled the (3,s) string from our instanton and found no closed singlet row. That leading action is incomplete: the off-diagonal instanton strings couple W to it at the same order. The result was dropped, and it says nothing about D490.
- D502's `check_massive_row.py` defines a functional `h` on a monomial of nonzero SU(2) weight, so it is identically zero. It is never used, so nothing in D502 changes.

## 9. What this leaves open

1. The other 60 cells per word of the complete Ā at α = 3. Does their sum with D531 give 8P(3)?
2. Are the SWY B.1 sections, with the chosen PCO averages, exactly twist symmetric on the pure [Λ;B] disks? If not, H must be computed.
3. Is the light space of Lemma 2 complete at zero momentum for the 33 channel of the pure D3 upper disk? This is the one place where a closed or 33 continuum could break the s = ∞ argument.

## Reproduce

    for f in check_relations.py check_eliminated.py check_chart_dependence.py check_cells.py check_numbers.py check_spectator_rate.py; do python3 -B $f || exit 1; done

Each takes under a minute. They import the D502 engine and need python-flint.
