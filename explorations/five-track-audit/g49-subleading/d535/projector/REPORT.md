# The b-less retained contacts of the propagated collar source

2 January 2027. Claude sub-agent. No second agent has refereed this piece and no specialist has checked it.

Conventions are those of `../CONVENTIONS.md`. Numbers are for α=3, ρ_U=1/6 and carry the same stripped phase as D531 equation (1), that is, the same as the recorded L4[+X0 K] numbers.

**Answer in one paragraph.** The rule is L4[Q_B χ] = Z_R(0) − Z_L(0), where Z is the four-open zero form at the two lower degenerations. It was checked absolutely, with its sign, on an integrated lower disk. For χ=X0 H the three allowed contacts all have the same size, |U/4|, and the fourth is absent. The two left NS contacts cancel in word1−word2. What survives is the word2 right Ramond contact, which is Y acting on the μbar leg. It is tiny, 4.42×10⁻⁸. Its partner is Y acting on the W leg before the upper disk. The pair cancels because γ c\* W μbar is neutral. **D531's retained parent number has the wrong sign**, because X0 was placed at the centre of the local disk although ξ(u) gives X a pole inside it.

## 1. Signs of the propagated source (PROVED, algebra)

- K = ¼∮dζ∫dv J O gives −Q_B K = +¼∮dζ J(ζ+x_e)W(x_e) − (charge residue). So S_up starts as +¼∮J W.
- With Φ_q=b_qΦ: Q_B(Ξ)=X(u)−X(y) and Q_B Φ_q=∂_qΦ. Hence (X(u)−X(y))Φ_q = Q_B(ΞΦ_q)+∂_q(ΞΦ), using ∂ξ(y)Y(y)=0. Also X(y)Φ_q → +¼ z′ J W.
- The D531 side and mirror orientations are exactly the counterclockwise ζ contour, so S_up = residue − Q_B(K − K_v). That is **σ=−1**.
- Since [X0,Q_B]=[X0,b0]=0, the propagated source is −X0(1−P0)(K+σK_v) + Q_B X0 H, with **H=+σ b0(1−P0)K_v/L0**. This confirms the form proposed in the task.
- X0P0K_v=0 and X0P0b0K_v=0. NUMERICAL: both fall as λ².

σ is kept explicit below as a factor. Another sub-agent's collar script reaches the same σ independently.

## 2. Boundary rule and the absolute fixture (NUMERICAL, `check_boundary_ward.py`)

`wick.py` is a literal free-field Wick engine with all three PCO branches: matter pairs, c∂ξ, and the split e^{2φ} term. It reproduces D531 equation (1) and its ξ-endpoint primitive with relative factor +1 to 13 digits. D531's sign for the two-matter branch is the only one with no quartic X–X pole.

Two different test states with b0χ≠0 were used: [ξ(u)−ξ(v)] J Y_d W and [ξ(u)−ξ(v)] V Y_d O. Their Q_B images need three PCOs, including matter pairs.

- Pointwise, F[Q_Bχ] = +∂_t Z[χ] on the left, compact and right parts of both words.
- Integrated over the whole lower disk, with moving maps, moving PCOs and both ξ joins:

| test state | word | L4[Q_Bχ] | Z_R(0) − Z_L(0) |
|---|---|---:|---:|
| first | 1 | −0.0077226134+0.0054236019i | −0.0077226129+0.0054236021i |
| first | 2 | (−3.3+3.6i)×10⁻¹⁰ | 0 to 4×10⁻¹¹ |
| second | 1 | 0.0248644875+0.0092456748i | 0.0248644961+0.0092456797i |
| second | 2 | (−8.5+6.6i)×10⁻⁹ | 0 to 2×10⁻¹⁰ |

The leftover difference comes from the finite-difference step used for the local derivatives. In word 2 the separate pieces are of order 10⁻³ to 10⁻² and still sum to zero, so this tests every join sign.

## 3. Census (PROVED by weight, ghost and picture counting, `check_inventory.py`)

Absolute L0=0 states:

- **Pure NS, picture −1:** ghost 0: Y. Ghost 1: V^M, c0Y. Ghost 2: C=cη, c0V^M. Ghost 3: c0C (this is D). Nothing else.
- **Mixed NS:** W and c0W.
- **Ramond:** canonical ghost ≥1, tilde ghost ≤2. X0 is nonzero only on t_0=c∂c e^{−3φ/2}S → −¼cηe^{φ/2}S (ghost 2) and t_1=c∂c∂ξe^{−5φ/2}S → +¼c e^{−φ/2}S (ghost 1). This is the D474 result. X0P0 without b0 therefore joins only canonical ghosts 1 and 2.

| neck | node ghosts | result |
|---|---|---|
| word1 left NS {D,Y}{H,μ} | 0, 3 | allowed: node Y, then D |
| word1 right R {Y,H}{D,μ} | 4, −1 | absent |
| word2 left NS {D,Y}{H,μ} | 0, 3 | allowed |
| word2 right R {D,H}{Y,μ} | 1, 2 | allowed: μ-type node on the parent, μ\*-type on the daughter |

So the claim that word2 has the R contact and word1 has none is correct. The counting here includes the intrinsic X0 on H.

## 4. Values (NUMERICAL, `check_contacts.py`; the ratios have exact reasons)

Let U = ⟨D(0) X0H′(1) μ(∞)⟩, with H′=H/σ, on the B.1 cubic.

    U   = −1.76770388 × 10⁻⁷ i      (20² and 32² nodes, two X0 radii, agree to 2×10⁻⁹)
    U/4 = −4.41925971 × 10⁻⁸ i

The four-open zero form, evaluated on the actual inherited maps and PCO contours at r=10⁻⁷, gives

    Z_L(word1) = Z_L(word2) = Z_R(word2) = U/4,      Z_R(word1) = 0.

| contact of +σ Q_B X0H′ | word1 | word2 | word1−word2 |
|---|---:|---:|---:|
| left NS, −Z_L | +4.41926×10⁻⁸ i σ | +4.41926×10⁻⁸ i σ | 0 |
| right R, +Z_R | 0 | −4.41926×10⁻⁸ i σ | +4.41926×10⁻⁸ i σ |
| total | +4.41926×10⁻⁸ i σ | 0 | **+4.41926×10⁻⁸ i σ** |

With σ=−1 the signed b-less contribution to word1−word2 is **−4.41926×10⁻⁸ i**.

Why the ratios are exact (PROVED given the inventory):

- The daughter [D,Y,Y_node] has only Q_B-closed legs and no modulus, so its PCO may be attached to Y, where X0Y=¼. Its output is D/4 on either side of D. Each cyclic PCO point separately gives ¼ numerically. ⟨D,Y⟩ is thereby normalised inside the same correlator.
- At r→0 both words give the same parent map f(w)=1+w/[α(1−w/2α)]. Hence equal left contacts.
- The word2 R daughter [Y,μ] returns μ with the coefficient +¼ of X0t_1. Its parent is a cyclic rotation of the same B.1 cubic.
- Hence the left NS contacts cancel exactly in word1−word2. This is the vanishing U(1) commutator of c with c\*.
- The ordinary retained Y/C pole has the same property: its coefficient is the same in both words, and so cancels in the difference (NUMERICAL here, exact in D531). It is projected out anyway.

The λ integral splits additively at any cutoff. The part λ<h scales as h².

## 5. Meaning and partner

U is the coefficient of the three-open transformation 𝒰 = σU γ c\* W μbar. The surviving contact is the part of {S,𝒰} in which the gauge term c μbar μbar\* acts on the μbar leg. It lands on the row γ c c\* μbar W.

| leg touched by c | where | coefficient in word1−word2 |
|---|---|---:|
| c\* | left NS necks of both words | −σU/4 + σU/4 = 0 |
| μbar | word2 right R neck | −σU/4 |
| W | word1, [Y,W]→W/4, then the same upper disk and the cubic [D,A′,μbar] | +σU/4 |
| pure Ramond node of Λ | either side | 0 (neutral) |

- **W partner, magnitude PROVED.** The only L0=0 output of [Y,W] is W. Its coefficient is ¼ for every cubic PCO point and either side, which was also checked numerically. The upper collar source is linear in W, so the same H and the same U appear.
- **W partner, sign.** In word1, Y lies between D and A. Meeting D is the lower end of its interval and meeting W is the upper end. By the rule of section 2 they carry opposite signs. With Y attached, the zero form is the constant U/4, so the interval sums to zero, just as word2 does on its own. The sign is therefore derived from orientation, not chosen to cancel.
- **Sum.** −σU/4+σU/4=0. The b-less terms are {S_gauge,𝒰}, which vanishes because γ c\* W μbar has U(1) charge zero.
- **Scope.** The W partner lives in the (Λ,W,Y)|(D,μbar) channel, not in the four-open functional L4. If a comparison contains only L4, the contact −4.42×10⁻⁸ i must be kept. If it includes that channel, both must be included and they cancel. The integrated bulk of that other channel was not computed.

## 6. The q=1 join

- The vertical term at q=1 is the endpoint of ∂_q(ΞΦ). It is already inside S_up = residue − Q_B(K−K_v). It makes no extra primitive, so no extra H. At q=0 the endpoint vanishes as q².
- On the fill the PCO is attached to Y, so the primitive is K alone and b0K=0. There is no b-less term from the fill.
- If the relative propagator is split at any cutoff λ_c, the hard and retained halves have opposite X0λ_c^{L0}K_v endpoints, and the two H integrals add to the same U (checked at 0.3 and 0.7). Nothing depends on λ_c.
- No further upper-to-lower b-less term exists in the *propagated* source: X0P0 kills the ghost 0 and ghost −1 parts of K_v and b0K_v.

## What failed

- **FALSE: collapsing X0 to the centre f_A(0) for K_v** (D531 section 6). The step is valid for K, where X is regular at J and O. It is not valid for K_v: η in X has a pole at ξ(u), and u=±1/(2α) lies inside the circle. The centre value is +1.72631×10⁻⁷ i, which matches D531's magnitude. The true circle gives −1.76770×10⁻⁷ i. The difference is exactly the residue at w=λu (checked source by source). X(0) also fails to commute with b0 and L0, so the identity for H would not hold with it. The same caution applies to any raw lower integral of X0K_v.
- Reading the word2 R contact as an isolated extra term is misleading. Word2 on its own has no net b-less contact, because its two ends cancel. The nonzero word1 total is what the W partner cancels.

## Open doubts

- The W partner's sign uses the interval argument. The five-puncture (Λ,W,Y) upper cell was not built or integrated.
- σ=−1 uses D531's oriented collar form and the literal ordering V Y W.
- The numbers are quadrature results, not interval bounds. Only α=3, ρ_U=1/6 was run.
- U depends on the chart. It is a field-redefinition coefficient, not an observable.

## Reproduce

`for f in check_*.py; do python3 -B $f || exit 1; done` (about a minute in total; needs numpy).
