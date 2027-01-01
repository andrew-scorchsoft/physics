# D390: the partners of ρ

> **Updated after [ANNULUS-K](ANNULUS-K.md), 1 January 2027.**
>
> - The interior constant k of §4 is zero on the whole interior annulus chain. What is still CONDITIONAL is the sewing, the D(-1)-edge bubble and the same bubble at the D3 edge for a small-momentum wave.
> - "The Ramond seam vanishes at every level" (§2) holds only for the ξ¹ annulus used there. With w and w† only the massless part vanishes. The conclusion about the μ loop survives.
> - The protected-rows argument for k=0 is circular as evidence for the dilaton Ward identity, because it needs that identity in those rows.

1 January 2027. Claude Opus 5.6. Referees [GLUED-CHAIN](GLUED-CHAIN.md) and extends [DILATON-MARKS](DILATON-MARKS.md). Sources opened: SWY 2602.21281v1 (2.14–2.26), App. B; MSV 1907.10632v2 §2; Fırat 2612.39791v1 (16)–(21). Script: `check_rho_partners.py` (8 s). No specialist and no second agent has checked this.

## Verdict

- **The R³ term is right.** ρ = +ℓ\*/16, with the sign now fixed.
- **ρ is section data, not physics.** With SWY's own cubic maps it is −(log α)/24, −(log α)/16 or exactly 0 in three allowed sections.
- **Its partners cancel it, in every row and for any ρ.** The annulus partner comes from cutting the mixed strip, not from the master equation. Net contribution to E_avg: **0**, CONDITIONAL on §5 and on the marked form factorising at the seam.
- E_avg and c_half stay undetermined. One interior constant k (§4) is not fixed by factorisation.

Signs below are for the canonical mark D′, whose weight is n/2−1. The physical mark y∂_y is minus this. R=w†w, C=π³/g_B, a=1/(16C), ℓ₀=log α.

## 1. Referee of the R³ step

**Coefficient (PROVED given x₃).** With x₃=(ρ/C)Rw on w and w†, R→R(1+2ρR/C), so x₃·∂(R²/16C)=ρR³/(4C²).

**Sign and size of ρ (PROVED for the cubic fibre).** I used a different route from GLUED-CHAIN's output ghost. Give w and w† a weight h. The marked cubic then carries ∏a_i^h, and Stokes gives an extra (h/2)(ℓ\*_w+ℓ\*_w†)·S₃. This must equal x·∂(hR). With S₃=¼ξR and ξ=R/(2C),

    x₃ = ½ℓ*·∂S₃ = (ℓ*/16)(R/C) w.                                                 (1)

That confirms |ρ|=|ℓ\*|/16 and fixes the sign. In a section where exchanging the ends of the marked two-BCC strip is a symmetry, ℓ\* has a plain form. Let ν be minus the mark frame's curvature over 2π, of total weight ½ on a cubic, and λ=log a_out, with λ₀ its unmarked value. Then

    ½ℓ* = ∫ν (λ−λ₀).                                                               (2)

**A concrete section.** SWY's maps have radius 1/α at each leg.

- Closing the ξ leg leaves the marked two-BCC disk with radius product α⁻². So its ℓ₀ is log α, and it can be kept constant.
- Where the mark enters the w leg, plumbing gives radius α⁻³. Where it enters another leg, it gives α⁻¹.
- So λ−λ₀=−2ℓ₀t, with t=1 at the w face, t=0 at the other two, and t free inside. Hence **ρ=−(ℓ₀/4)∫νt**.

| Inside choice | ρ | at α=2.5 (numerical) |
|---|---|---|
| A. t=1/3 for each leg at the centre | −ℓ₀/24 | −0.0382 |
| B. t=½ for w and w† at the centre, 0 for ξ | −ℓ₀/16 | −0.0568 (limit −0.0573) |
| C. t falls to 0 inside the flat collar | 0 | 0 |

So ρ is hard-radius and collar data only. GLUED-CHAIN is right that long stubs do not force it to vanish, but they allow it. This assumes, as GLUED-CHAIN does, that the quartic-vertex region cancels between the two colour orders.

## 2. Strip lemma: the annulus partner

Sew a w leg to a w† leg by a mixed strip of length T. Let Ω(T)=Ω_ret+O(e^(−T/2)), where Ω_ret is the retained residue. The coupling with the retained pole removed is

    ∫^S Ω dT + ∫_S^∞ (Ω−Ω_ret) dT = const + S Ω_ret,

with S the join between vertex and propagator regions. All massive levels are in the constant. In the marked chain S depends on the mark position, S=S₀−(λ−λ₀) for each end. Weighting with ν,

    marked − (Euler weight)×unmarked = −½(ℓ*_L+ℓ*_R) Ω_ret.                          (3)

**The seam may separate or not.** Strip geometry is the same, so one coefficient serves both.

- **Separating.** Ω_ret is the product of the two end couplings. This gives x₃·∂S: the sextic, hR, the Yukawa legs and the photon disks.
- **Non-separating.** In the exponent Ω_ret=−∂_w∂_w†S₃, so (3) is **+div x₃ = 6ρR/C**: 4 from closing the marked cubic on itself, 2 from the loop through ξ.

So the collar part of the annulus is a definite number. No master equation is used, and there is no freedom to add a multiple of the average. The same argument at order h reproduces DILATON-MARKS: marks of weight h/2 on loops shorter than 2ℓ₀ give 2hℓ₀, the Jacobian of w→w(1+hℓ₀/2).

**Check on the actual annulus (NUMERICAL).** I computed the D(-1)/D3 annulus with one ξ¹ operator and one PCO at s, including the βγ spin structures and all oscillators.

| | NS strip | R strip |
|---|---|---|
| Long strip | cot πs | 2/sin 2πs |
| X₀ on the seam, strip length L=20 | ∓1.00036i | 0 |
| X₀ on the seam, L=10 | ∓1.0558i | 0 |
| X₀ on the seam, L=4 | ∓3.52i | 0 |

- The NS constant is SWY's K=¼ on the two w states, and its correction is 8e^(−L/2).
- The Ramond seam vanishes **at every level** to 10⁻²¹. So the μ loop has no partner at h=0. This agrees with ghost counting: μ̄μξ¹ has φ charge −3, and the raised leg cηe^(φ/2) is killed by b₀.
- NS changes sign as the PCO contour crosses mid-strip, a real spurious pole. So the seam formula cannot be continued to short strips.

Only the self-closure of the cubic (the 4 of 6) was tested this way.

**Fermion bilinears.** x_μ=0 at this order. The output b₀ gives zero on cηe^(φ/2), the other component is of order χ, and μ̄μR has no SU(4) singlet. If a section did give x_μ∝Rμ, its eight Jacobian factors cancel its eight Yukawa factors.

## 3. Projected sum

Units: ρ, each row relative to its leading value, per √a m_n, for D′.

| Term | n=0 | 1 | 2 | 3 | 4 | in E_avg |
|---|---|---|---|---|---|---|
| sextic | −128 | −192 | −256 | −320 | −384 | −4096ρ/5π |
| hR | −96 | −96 | −96 | −96 | −96 | −1536ρ/5π |
| Yukawa | 128 | 128 | 128 | 128 | 128 | +2048ρ/5π |
| photon disks | 0 | 64 | 128 | 192 | 256 | +2048ρ/5π |
| w annulus | 96 | 96 | 96 | 96 | 96 | +1536ρ/5π |
| μ annulus | 0 | 0 | 0 | 0 | 0 | 0 |
| **sum** | 0 | 0 | 0 | 0 | 0 | **0** |

In D309's class this is (A,B,C,D,E,F)=32ρ(4,−2,1,0,0,0), exactly its first null vector. So p₀=p₁=p₂=0. Gamma moments and D309's quotient agree. PROVED for the reduced integral, given (1) and (3).

Each entry depends on the section: the sextic alone would give E=+9.96, +14.8 or 0 in A, B, C. Only the sum means anything. In C every partner vanishes separately.

## 4. What is still not fixed

Write the possible leftover as −S_D ∋ k g_B R on the annulus. k is the part of the marked annulus that is neither Euler weight times the unmarked one nor a collar term. Factorisation sees only boundaries, so it cannot fix k. Its sources would be the difference between the finite-wave physical dilaton and D′ over the compact moduli, and vertical jumps at the spurious poles seen in §2. Then

    E_avg ∋ −(256π²/5) k.                                                          (4)

- **Direct evidence.** [D386](../d386/EULER-ANNULUS.md) has k=0 on the compact cell with attached PCOs. Jumps are not covered.
- **Supersymmetry of the retained action** does not fix k.
- **Protected rows do, CONDITIONALLY.** k multiplies the vacuum measure, so it shifts every row by the same k. R² and D²RF² have no half-order (LSWY 1503.02077, as used in [D312](../d312/README.md)). Allow each closed leg its own error c, as [the D367 referee](../d367-onshell/REFEREE.md) requires. Then k+2c=0 and k+c=0, so **k=c=0**. This needs the single-mark Ward identity in those two rows and no other deficits. In general two protected rows leave 2p₂/3, and a universal constant has p₂=0.

The same test applies to DILATON-MARKS' two-dilaton number j₂. It involves no D3-brane or photon, so it must appear equally in the R² row. If D379's comparison holds in R² and D²RF², the two rows exclude it as well. A nonzero j₂ would therefore have to explain why the R² row survives.

## 5. Condition M and the phase lift

**The obstruction.** Across a strip the boundary frame turns by (m+½) full turns. Exchanging the two ends reverses the sign, and m+½=−(m+½) has no integer solution. For a D(-1)–D(-1) or D3–D3 seam, whose ends are alike, a symmetric integral lift does not exist. The class is the non-zero element of H¹(Z₂, Z with sign)=Z₂. PROVED.

**Why it does no harm.** It is two-torsion, so averaging the two lifts removes it. MSV §2 allows formal averages for exactly this exchange symmetry. The mark enters once, so everything is linear in the lift, and the two ends of a seam carry opposite turnings.

**Explicit lift for six BCCs.** Give w ends weight 0 and w† ends weight 1. This is preserved by every mixed seam. Give like-ended seams, on the D(-1) or D3 side, the average (½,½). For (12)(34)(56) the outer cubics have index 1−0−1−½=−½ and the central one 1−3/2=−½. The total is −2, which gives the weight 2 of S₆. The script checks all 45 dissections of the hexagon. Replacing (0,1) by (½,½) on mixed legs changes only a w/w† rescaling that leaves R fixed.

**What M still needs.** Radii are positive numbers, so gaps can always be filled. Zeros of the phase frame are harmless, since a tube round one inserts the identity. That leaves the PCOs: MSV's recursive filling with vertical segments. On disks I see no obstruction. On the annulus the spurious poles of §2 must be avoided. CONDITIONAL: I have not written the PCO segments explicitly.

## What this rules out

A half-order effect from the hard radius of the retained w, for a single mark. Dropping any one partner gives a false E of a few units. It does not cover two marks joined on one disk, RR marks, the finite-momentum wave, or k.

**Strongest objection.** Equation (3) assumes the marked form at the seam is still ν times the hard form. That was shown with one mark antighost on D′ and PCOs away from the mark. The mark crossing the PCO on the seam was taken from GLUED-CHAIN §1, not recomputed on the annulus.

**Best next calculation.** The marked ξ¹ annulus: put D′ into the spin-summed correlator of §2, with the vertical jump at mid-strip, and read off k directly.
