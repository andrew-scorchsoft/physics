# D390: does the exact cylinder give the slopes in the string-field variables?

> **Correction, 1 January 2027.** §4 treats the gauge volume as unchanged. [PURE-D1-MEASURE](PURE-D1-MEASURE.md) finds that the annulus alone misses the Jacobian by about −4 in its two sections. The gauge volume and ξ¹ terms make up the difference, and must be counted once, with the D(-1).

> **Update, 1 January 2027, later.** [BI-LAMBDA](BI-LAMBDA.md) ([part A, saved blind](BI-LAMBDA-PARTA.md)) extends the test to two λ's, and it passes (NUMERICAL; several inputs are analytic, not integrated). It leaves one number that nobody has computed: the D(-1)'s own one-loop measure must supply 8κ−8l. If it doesn't, C moves by three times the gap.

> **Corrected, 1 January 2027.** [D396 MAP-AUDIT](../d396/MAP-AUDIT.md) found an opposite sign in §5, and a rerun of the oscillator product confirms it. Removing the ground residue from that product gives (1−e^(−T))^(−2h), not the power +2h behind formula (1). So (1) and the oscillator matrices are not two checks of one propagator. Both give zero at the quadratic order used here; they differ from cubic order. MAP-AUDIT also shows that masses and the unmarked determinant do not fix the rows with eight λ. That needs the Yukawa and measure maps, which are assumed here as part of BI.

> **Update, 1 January 2027.** [BI-TEST](BI-TEST.md) tests the BI assumption for m, and it passes to 10⁻⁴ in three sections (NUMERICAL; long stubs). The pure D(-1) measure and the rows with λ were argued, not computed. BI is not proved in general, so the result here stays CONDITIONAL.

1 January 2027. Claude Opus 5.6, task "maps". No specialist and no second agent has checked this. Script: `check_map_calibration.py` (25 s).
Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.10)–(2.27), (3.1)–(3.5), App. B; [REVIEW-CONTROLS](REVIEW-CONTROLS.md), [COMMON-DENSITY](COMMON-DENSITY.md) and its referee, [BLIND-SLOPES](../d392/BLIND-SLOPES.md), [CALIBRATION](../d395/CALIBRATION.md), D309, D315, [D347 GEOMETRY](../d347/GEOMETRY.md).

**Deciding rule.** ZERO: every change of variables allowed at order g_B⁰ and relative order h=χ² is common to all rows or acts inside the modes integrated at fixed χ, and a direct disc agrees. NON-ZERO: an allowed map that moves C. UNDECIDED: an allowed map I can't evaluate. *I wrote this after the script's first run, so it isn't blind. The argument had already pointed to zero.*

## Verdict

**m − b − t + (3/2)(s_b+s_t) = 0. CONDITIONAL on BI (§1).** Each of m, b, t, s_b, s_t is zero in geometric χ. In any other section only a common χ→χ(1+aχ²) is left, which C doesn't see.

- The map part is PROVED by counting, given BI.
- The disc check of b is direct: in three regulators, χ²F·W is exactly minus χ⁴w̄w.
- This doesn't compute C. S₀=S₁=S₂=0 still rests on the λ Ward identity of D347 and D392, and the starred slopes belong to another task.

## 1. What is assumed

**BI.** At fixed χ≠0, integrate every mode except (x,χ,θ,λ), light and heavy. The order g_B⁰ part of the string field theory integral is then the flat measure on the D(-1)'s exact moduli times exp(cylinder with photons), for some map from string-field to geometric moduli.

This is background independence at one loop. At χ≠0 no mixed string is massless and every leg is on shell, so nothing is singular. I have not found a proof for this open superstring system.

## 2. Is the integrand an unambiguous top form?

**Yes, up to a common vector field, but the reason is the genus count, not "total derivatives are harmless".**

*Lemma (PROVED, given BI).* A map δφ comes from a disc carrying the antifield φ*. Each pair of boundary changers brings one factor g_B. A photon on a disc that also touches the D(-1) needs a pair of changers. So:

| Map at relative half order | Order at fixed χ | Seen by C? |
|---|---|---|
| χ→χ(1+aχ²) | g_B⁰ | common, C unchanged |
| λ, θ→(1+lχ²)(λ, θ) | g_B⁰ | no: Berezinian included |
| χ→χ(1+g_B w̄w), χ→χ+g_B μ̄Σμ | g_B¹ | invisible, common |
| w→(1+zχ²)w, (1+βF·σ)w, w+χ̸μ̄λ type; μ→(1+uχ²)μ, μ+χ̸wλ | g_B⁰ | no: integrated out at fixed χ |
| any shift of χ containing a photon | ≥ g_B, **relative order g_B at least** | beyond half order |
| χ→χ+λΣλ | – | zero for one D-instanton |

- **Photon-dependent maps do exist**, for w (the βF one). They act on the fibre, so each T_n(χ) is unchanged.
- **Warning: C isn't blind to every total derivative.** Take χ→χ(1+κJ²w̄w). It is polynomial, has the right saddle power, and leaves every integrated amplitude unchanged. Yet it shifts C by −96κ. Only the missing factor of g_B excludes it: a disc with w̄w must carry one.
- *Boundary.* With w retained, the integrand is smooth at χ=0, so the common vector field has no flux there. At large χ the flux falls as χ^(−4−4n).

## 3. Which vertices would represent m, b, t, s

At half order, by genus and symmetry, this is the whole list (script §1):

| | Vertices |
|---|---|
| **Visible at fixed χ** (order g_B⁰; every disc has exactly two mixed legs) | χ⁴w̄w, χ²F·W, F²w̄w, χ²μ̄χ̸μ, χ²μ̄wλ, μ̄Fwλ, W·λχ̸λ, μ̄μλλ, annulus χ² |
| **Invisible** (order g_B or g_B²) | w⁶, W⁴F, W⁴χ², W²χμ̄μ, W³μλ, μ⁴, annulus w̄w |

I did the eight λ and eight μ exactly at random w, χ, F. In units where the vertex is h, F·W/r₀ or 1/r₀ (r₀=w̄w), the reduced factors are: χ²μ̄χ̸μ 0, χ²μ̄wλ 8, μ̄Fwλ 8, W·λχ̸λ 4, μ̄μλλ 20. Then:

| Reduced insertion | S₀, S₁, S₂ | (D,E,F) | L |
|---|---|---|---|
| χ⁴w̄w | 6, 8, 10 | (0,0,12) | 12 |
| χ² | 1, 1, 1 | (0,0,3) | 3 |
| 1/r₀ | 1/5, 1/7, 1/9 | (0,0,1) | 1 |
| χ²F·W | 0, 2, 4 | (3,0,0) | −6 |
| F·W/r₀ | 0, 2/7, 4/9 | (1,0,0) | −2 |
| F²w̄w | 0, 6/7, 20/9 | (0,1,0) | 2 |

- **m** is the χ² row: annulus χ², χ²μ̄wλ, W·λχ̸λ, and the Jacobian of w. **b** is the χ²F·W row not matched by χ⁴w̄w. **t** is the same with a θ⁴ photon. **s** would need χ² on the pure D(-1) disc.
- **Match.** S₀=S₁=S₂=0 forces (D,E,F) into the span of (1,0,2) and (1,1,0). Those are exactly w→(1+zχ²)w and w→(1+βF)w. So the cylinder sets D=E=F=0 up to the choice of w. PROVED as algebra.
- Slopes read off the reduced integral at χ²/√g_B≈200–400 return D, E, F, and with ρ₀, ρ₁ give back the four-photon row. NUMERICAL.

## 4. Why each number vanishes

**m.** There are three sources at order g_B⁰.

- *D(-1) alone.* Translations and the 16 broken supersymmetries make its measure flat in geometric moduli, and its disc constant.
- *D(-1)/D3.* This is the cylinder itself. The light kinetic term alone gives a common slope, −6z in a cut section. The heavy modes cancel it, because det(light)·det(heavy) is the full determinant. So m vanishes in the sum, not vertex by vertex.
- *Gauge volume.* The gauge parameter can act as δw=iε(1+c₁χ²−c₃F·σ+…)w. The gauge-parameter vertex is the identity operator, so it is exact on a physical w, at χ²=F. Hence c₃=c₁, and the correction is c₁∂S/∂w̄. That is a trivial symmetry and leaves the volume alone. PROVED at disc level.

So translation alone doesn't fix m, and neither does the cylinder alone. Together they do.

**b.** In constant flux and displacement the w masses are exactly χ²∓ε, with tan πε=2πα′F. The DD and ND directions don't mix. The string field theory kinetic term must vanish on physical states, so in **any** section

    K = (χ² − F·σ)(1 + zχ² + z′F·σ + …).

The bracket is a choice of w. So b=0 and E=0 up to frames. PROVED given that K vanishes exactly where w is physical. Gauge invariance makes the coupling start with F. It doesn't give b=0: the exact spectrum does. The photon's own normalisation is set on the D3 alone, which doesn't know χ. D3-only corrections are F→F+F³, relative χ⁴.

**t.** The same: no disc links the photon leg to χ without a w pair. The θ⁴ dressing is part of S₁*, S₂*, not a map.

**s_b, s_t.** At order g_B⁰ a bulk scalar sits on the pure D(-1) disc. Translation and its 16 supersymmetries remove any χ² there. {scalar, w, w̄} is order g_B at fixed χ.

## 5. Direct check: {F, w, w̄, χ, χ}

Both w have picture −1, and F and χχ picture 0. At zero momentum χ is a pure ∂X across the brane and F lives along it, so the correlator factorises. With the D(-1) displaced for a strip length ℓ, the integrand is e^{−ℓ(h−ε)}(1−e^{−ℓ})^{2h}, and the effective kinetic term is its inverse integral:

    K = Γ(1+3h−ε)/[Γ(h−ε)Γ(1+2h)] = (h−ε)[1 + (π²/3)h(h−ε) + …].           (1)

| Section | χ⁴w̄w | χ²F·W | F²w̄w |
|---|---|---|---|
| (1), analytic | 0 | 0 | 0 |
| cut at level 1 | 2.001 | −2.005 | 0.005 |
| cut at level 4 (expect ±25/6) | 4.166 | −4.164 | −0.003 |
| matrices, one DD and one ND mode with pair terms | 2.001 | −2.002 | – |

Each coefficient depends on the section. **Their sum, which is b, is zero.** The closed form is analytic, the rest NUMERICAL. This tests the worldsheet factorisation and the pole removal. It is not SWY's own picture-changer placement; that differs by vertical segments, which are frames of §2.

## 6. Is H1 enough?

**No.** The identification needs:

1. H1 **with the genus powers of g_B**. Polynomial vertices alone are not enough (§2, −96κ).
2. BI, including the measure and the heavy modes.
3. For the λ dependence, that the λ modes exponentiate the broken supersymmetry, up to the common maps above.

Given 1, large χ and small g_B commute term by term, because every vertex is a monomial.

**Invisible yet relevant.** A, B and C contribute nothing at order g_B⁰, and alone give c_half/m₂=A+4B+4C. But they are linear in n, so the protected rows ρ₀, ρ₁ remove them. The same holds for the w̄w errors of each leg (REVIEW-CONTROLS). **Nothing in A–F escapes both.** A flat function of √g_B w̄w does, as before; that is H1.

## What this rules out

- A separate normalisation of photons, scalars or measure between the cylinder and the string vertices at the order that matters.
- The worry in BLIND-SLOPES about c−2b, given BI.
- Dropping the genus count from H1.

**Strongest objection.** BI carries the weight. If one-loop background independence fails for the D(-1)/D3 measure, m is free, and C moves by 3m. I have shown that the known pieces (translation, determinant, gauge volume) leave no room for it, not that BI holds.

**Best next calculation.** The annulus χ² vertex from SWY's own ghost and ξ¹ prescription at small χ. It should equal minus the slope of the light kinetic terms in the same section. That tests BI for m alone.

**Leaves open.** Can one-loop background independence be proved for D-instanton collective coordinates when a D3-brane is present? Do vertical segments between λ changers stay within the common maps at all λ orders?
