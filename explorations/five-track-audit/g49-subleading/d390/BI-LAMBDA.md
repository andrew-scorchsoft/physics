# D390: background independence with two λ's

> **Update, 1 January 2027.** [PURE-D1-MEASURE](PURE-D1-MEASURE.md) computes the missing D(-1) number and gets the 8κ−8l needed here, once ξ¹ and the gauge volume are counted. That is **not blind**: it added a missing term and fixed two signs and a factor after seeing a mismatch. It also finds that the four-φ vertex must be cyclic, which the blob weights here are not. That shift was argued, not computed, to be the same on every disc.

1 January 2027. Claude Opus 5.6, task "bilambda". Script: `check_bi_lambda.py` (15 s), my own code. No specialist and no second agent has checked this.
Extends and referees [BI-TEST](BI-TEST.md). Also opened: [MAP-CALIBRATION](MAP-CALIBRATION.md), [REVIEW-CONTROLS](REVIEW-CONTROLS.md), [D396 BV-REVIEW](../d396/BV-REVIEW.md) §2, [D396 MAP-AUDIT](../d396/MAP-AUDIT.md) §3, [D347 GEOMETRY](../d347/GEOMETRY.md) (1)–(3), SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.10)–(2.26).

## Criteria

Vertices, per h=χ² relative to leading order: K_w (z), K_μ (u), the Yukawas μ̄wλ and μw̄λ (y), direct w̄wλχ̸λ (q), direct μ̄μλλ (v), Yukawa with a photon (y_F). Two maps are allowed, both defined on the D(-1) alone: χ→χ(1+κh) and λ→λ(1+lh).

- **PASS:** N ≡ 2y+q+v−z−u equals 2l−3κ to 3×10⁻³ in two sections. The three rows S₀, S₁, S₂ must then follow from the **same** κ and l, and C must move by less than 10⁻².
- **FAIL:** a mismatch above 10⁻² in both sections, or maps that differ between rows.

*Order of work.* Part A was saved before I opened BI-TEST. For part B I had the closed forms on paper before I wrote these criteria. The numbers came afterwards, so B is not blind.

## Verdict

**PASS, NUMERICAL and CONDITIONAL.** The conditions are long stubs and the D(-1)'s own one-loop measure being flat (§5). One pair of constants (κ, l) fits all three rows. The Yukawa slope alone does **not** obey the field-map rule. It misses by 20 to 30 units, and the two direct λλ vertices make up the difference.

This removes one objection to the route's zero. It doesn't compute c_half.

## 1. Part A: blind check of BI-TEST

In a flat section with no stubs, I get z=u: 2H_N with a cut at level N, 2(1−log ε) with a point cut at distance ε. A stub on w shifts z only. The sum rule is A+4u−2z=0, and a common position map enters as z∋2κ, u∋κ.

- **Agrees** with BI-TEST on the sum rule, on κ_w=κ_μ being one D(-1) constant, and on c′(0)=0 (strip lengths measured between pair midpoints). My u differs from its −2a because my pair cells are small. That is a choice of section.
- I didn't recompute its annulus. Below I use its κ and its long-stub result A=2z−4u.

**Regions missing from both its list and its check:**

| Region | Effect |
|---|---|
| Four χ's close together on the w disc | Harmless: only an inverse power of the cut, by scaling (ARGUED) |
| λχχ close together | Real. It gives l. It can't appear without λ |
| Pure D(-1) annulus | Must supply the Jacobian 8κ−8l. Not computed there or here |
| Unequal weights p, 1−p for the picture changer at a χχ collision | Real. On the Yukawa disc the μ side alone leaves a term ∝(p−½) log ε. It would have to cancel against ξ¹ exchange on the w side. **Not computed** |

## 2. The three discs

Stubs: χ cubic a+a, λ cubic b_w+b_μ, two-χ blob of length c_w(x). All correlators come from bosonised charges.

- **{μ̄,μ,λ,λ}.** The integrand is exactly constant in the separation of the λ's. Removing the long w strip leaves v=2b_w.
- **{w̄,w,λ,λ,χ}.** One picture changer X(p) is needed. Its correlator doesn't depend on p or on the λ positions. So every bulk region is zero, and q comes only from the wall where X crosses χ: q=2(a+b_μ). The sign is fixed because the full amplitude can't depend on where the long strip is cut.
- **{μ̄,w,λ,χ,χ}.** Pairs of χ's sit before λ, across it, or after it. After it, the long μ strip carries X₀, which brings a wall. I use the exact wall one-form beside λ. Logarithms cancel between the three regions, and so do two leftover constants ±1:

      y = ½∫c_w f − 2a − b_w − b_μ + l,      f(x)=1/(2sinh²(x/2)), finite part.        (1)

- **l** is the wall around the λχχ blob minus what the pair-regulated integral holds inside. With weight 1 on the χ nearer to λ inside a ratio r, and ½ otherwise, l=−2 ln[(1+r)/(1−r)], whatever the blob's shape. A closed-string probe of the D(-1) alone sees the same l.
- **One photon.** Its coupling to w fades smoothly across λ, with no leftover constant. So y_F=a_F+b_w, with a_F the photon stub.

## 3. Numbers

| | I: a=b_w=b_μ=7 | II: a=8, b_w=6.5, b_μ=9.5, curved, skew blob, r=0.4 |
|---|---|---|
| z, u | −11.29, −12.88 | −12.93, −14.89 |
| y | −34.765 | −41.271 |
| (z+u)/2 | −12.084 | −13.910 |
| q, v | 28, 14 | 35, 13 |
| N | −3.3620 | −6.7221 |
| 2l−3κ | −3.3620 | −6.7221 |
| S₀, S₁, S₂ | −13.45, −17.93, −22.41 | −26.89, −31.33, −35.78 |
| 8l−2κ(6+2n) | the same to 10⁻³ | the same to 10⁻³ |
| Shift of C, with the D(-1) Jacobian | 0 to 10⁻³ | 0 to 10⁻³ |
| *C without q and v* | −616 | −680 |
| *C without v only* | −280 | −260 |
| *C with the Yukawa not transported* | 408 | 504 |

The last three rows are controls, so a wrong Yukawa or a dropped vertex would show.

**Row by row.** S_n uses the light integral's own weights: 8 for the Yukawa, 4 for q, and 20/(5+2n) for v. I recomputed 8, 4 and 20 at random w and χ. The v term is **not** common to the rows. It is compensated by y_F, because both come from w→w+sμ̄λ. Averaging v before checking the rows would hide an error here.

## 4. D396's countermodel

- Its formula is right for the light integral, and it agrees with the weights 8 and 4. It omits the quartic μ̄μλλ, which enters with weight 20 at the same order.
- K_w→1+Uh, K_μ→1+Uh/2 with the Yukawa untouched gives S_n=−6U and ΔC=−18U here too. The test sees it.
- The "¾ rule" is the case u=z/2 of y=(z+u)/2. In these sections that isn't the right rule for y alone. The general one is

      y = (z+u)/2 − (q+v)/2 + l − (3/2)κ.                                                (2)

  The measured discs satisfy (2). They don't satisfy the ¾ rule, and needn't.

## 5. The annulus and the exact cylinder

**Annulus with λλ.** With zero flux, λλχᵏ vanishes for every k: a dotted singlet of two λ's is a 10 of SU(4), which no power of χ contains, and a dotted triplet has nothing to contract with (PROVED, symmetry). The first allowed terms are Fλλχ and λ⁴χ². With light strips removed the annulus is analytic in χ, so next to the light loops, which go as Fλλχ/h³ and λ⁴χ²/h⁴, they are smaller by h³ and h⁴. So at relative order h the light loop must match the cylinder with no help from the annulus except the common A. I counted this. I did not evaluate those annulus coefficients.

**Exact cylinder (compared last).** D347 (3) gives 2J(L·χ)/h³ for one photon and two λ's, with no relative h. Discs give the same: at separation h the integrand is χe^(−hs), so the λλ mass term is exactly χ/h. In string-field variables the light loop has slope 2l−5κ, which is the map alone. The file LAMBDA-CYLINDER.md named in my task didn't exist, so I used D347.

**The map.** χ→χ(1+κh), λ→λ(1+lh), the same for every row. C is blind to both **only if** the D(-1)'s own measure supplies 8κ−8l. Without that, C would move by 24(l−κ).

## What this rules out

- Given the conditions above, a row-dependent error in the route from the Yukawa or from direct λλ vertices, at two λ's and one photon.
- Reading λ normalisation off the kinetic terms, or off the Yukawa, alone.

## Strongest objection

- As in BI-TEST, every stub length cancels by construction if no region is missed. What is really tested is that the constants and weights match.
- Finite-stub corrections of order e^(−2a) are dropped.
- **Not everything in §3 was integrated.** I integrated the bulk and walls of the Yukawa disc, and z. But q and v are analytic results typed in, A=2z−4u is BI-TEST's result assumed, and l comes from the flat λχχ blob and is added to y by locality. So the S_n rows test the weights and the vertex list, not the annulus again.
- The sign of q rests on an argument (independence of the strip cut), not on a separate calculation. The opposite sign would fail.
- The quadrature for l is only good to about 0.014. After the first run I replaced it by the closed form, and then tightened the row tolerances.
- κ isn't independent here: it cancels from the match.

**Not done:** the θ-dressed rows; four or more λ's beyond the shared quadratic structure; unequal changer weights with ξ¹; the pure D(-1) annulus; the annulus coefficients of Fλλχ and λ⁴χ².

**Best next calculation.** The pure D(-1)/D(-1) annulus with χχ, in this section. It should equal 8κ−8l, with κ and l from the same blobs. Everything now rests on that number, and it can fail.

**Leaves open.** Does the D(-1)'s own one-loop measure give exactly the Jacobian of κ and l? With unequal changer weights, does ξ¹ exchange cancel the leftover logarithm?
