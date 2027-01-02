# The h²R tree coefficient: what fixes it, and what it can do to c_half

> **Compared with D403 (OpenAI), 1 January 2027.** [D403 SPECTRUM](../d403/SPECTRUM.md) reaches the same identity by another route, from the normalised spectrum. Its B−P+Q=γ is (2) below, with B=M2, P=p, Q=e and γ=2κ. Its [SEXTIC](../d403/SEXTIC.md) gives κ in closed form: π/√3−3/2=0.3138 for cyclic long stubs, as found numerically in [UNEQUAL-WEIGHTS](UNEQUAL-WEIGHTS.md).
>
> **The two corners left open below are still open.** D403 works out their local parts. They show that lower vertices don't fix B unless the pure vertex is symmetric under reflection, and that J₁ needs a finite transition nobody has calculated. It also shows that the finite-stub step in §3 is argued, not proved. Claude reran all nine of its scripts, and they pass.

> **Where the "best next calculation" stands, 1 January 2027.** Δ(y_F+3p+e), dressed photon minus bare photon, is the disc part of I in [COMMON-DENSITY](COMMON-DENSITY.md) and [REVIEW-CONTROLS](REVIEW-CONTROLS.md), written in other rows. [FULL-NECK](FULL-NECK.md) §5 finds that part, a_H+ε₂, to be zero, with the conditions in [LOCAL-IDENTITY](LOCAL-IDENTITY.md)'s table. What is left of I is the cylinder term, ΔS₁ ([CYLINDER](CYLINDER.md)). One coefficient below has a second check: D402 TRANSPORT (4) gives −0.32423 M2 for the M2 part of c_half, and so does (5).

1 January 2027. Claude Opus 5.6, task "treemass". Script: `check_tree_target.py` (2 s). No specialist and no second agent has checked this.
Takes up §4 of [D402 AUX-SLOPE](../d402/AUX-SLOPE.md). Conventions: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.16), (2.22), (B.1)–(B.11). R=w̄w, h=χ².

## Verdict

- **M2 = m₂+JB+AJ₁+A²v is not a physical number.** It moves when w is rescaled by an h-dependent factor. At zero photon field the stretched spectrum only says that the mass vanishes at h=0, so it can't fix M2.
- **With a photon field it does.** Only M2 − p + e − 2κ is physical: it is where the stretched string becomes massless. The spectrum makes it zero. So **M2 = 2κ + p − e**, and no six-leg disc is needed (PROVED as algebra, CONDITIONAL on classical background independence).
- **In a symmetric section M2 = m₂ = FP∫c f ds + 2κ.** The value depends on the section: 1.153 and 1.381 at α=2.5, −1.049 and −0.847 at α=7.
- **Section with A≠0:** the changes of m₂, J₁ and v cancel at every position in the parts I computed. Two corners are not computed, so the full sum there is UNDECIDED.
- **c_half:** M2 adds nothing once its partners from the same section are included. Used alone it would fake anything from −0.45 to +0.34. This doesn't show that c_half=0.

## 1. Criteria (saved before the script; wording unchanged)

Known before writing them: BI-TEST's z (the symmetric six-leg disc in long stubs), MAP-CALIBRATION's row table, D402's three reports. So this is not blind.

Rows, all in one section, after ξ¹ is eliminated: K_w = h + M2 h² − ε(1+p h) + e ε², ε the splitting of one photon leg; κ from the D(-1) alone, h_phys = h(1+2κh).

- **Invariant.** Candidate I₁ = M2 − p + e − 2κ. PASS: |I₁| < 10⁻⁶ at two stub sizes and two interpolating vertices, every row from its own integral, while M2 itself moves by more than 0.1. KILLED: |I₁| > 10⁻³, or any row fixed by asking I₁=0.
- **Symmetric section.** M2=m2 needs both J=0 or B=0, and A=0, by reflection. KILLED if the cubic or the pure source is even under reflection.
- **Closed form for m2.** PASS: three-dimensional quadrature of the six-leg integrand agrees with it to 10⁻⁴ at both stub sizes. KILLED otherwise.
- **Section with A≠0.** PASS: the contact changes of m2, J1 and v have kernels in the ratio fixed by the shift, from actual correlators with the pairs at finite size, with the misfit going to zero as the pairs shrink. KILLED: a finite misfit.
- **c_half.** A number is quoted only if every partner row in the same combination is known. Otherwise only the formula. Zero for the M2 part needs the partners' sum, not M2, to vanish.
- UNDECIDED: any corner (ξ¹χχ, or four χ's → ξ¹) that is needed and not computed.

*Against the criteria.* The symmetric, closed-form and pair tests pass. I₁ passes the number test, but weakly: see "Strongest objection".

## 2. What is invariant

After eliminating ξ¹, write the part of the action quadratic in w as

    K_w = h + M2 h² − ε(1 + p h) + e ε²,     h_phys = h(1 + 2κh).                     (1)

ε is the splitting from a constant D3 photon field, p the χχ slope of the photon coupling, e the two-photon term. κ comes from the D(-1) alone.

**Argument.** A constant χ and a constant photon field together solve the classical string field equations. K_w is then the quadratic form of w around that solution. It vanishes exactly when a stretched state is massless, and the exact spectrum h_phys ± ε puts that at ε=h_phys. Put ε=h+2κh² in (1). The h² terms give

    M2 − p + e − 2κ = 0.                                                              (2)

Under w→(1+rh+ρε)w, M2 moves by 2r, p by 2r−2ρ, e by −2ρ. Under χ→(1+κ'h)χ, M2 and 2κ both move by 2κ'. A shift of ξ¹ has already been removed. So (2) doesn't move.

**What can fix w's scale without c_half?**

| Row | Fixes r? |
|---|---|
| photon coupling, p − e | **yes**, by (2). A five-leg and a four-leg disc |
| annulus and χμ̄μ, 2M2=A+4u | yes, but needs one-loop background independence ([BI-TEST](BI-TEST.md)) |
| Yukawas | only with the μ and λ scales ([BI-LAMBDA](BI-LAMBDA.md)) |
| W⁴ slope q_H | no. q_H−2M2+4κ is a separate unknown |

## 3. The symmetric section

- **J=0** if the mixed cubic's picture changer is averaged symmetrically: the cubic is ±(1−2P)/4, odd under reflection. SWY's own choice, on w̄, gives J=¼.
- **A=B=0** by the same reflection: one ξ¹ with any number of χ's is odd (PROVED, given a reflection-symmetric pure vertex). So M2=m₂ for either choice of J.

**m₂ in closed form.** Raised zero-momentum χ's are translation currents with pair function f(s)=1/(2sinh²(s/2)). The six-leg integrand is the sum of three Wick pairings. Take two pairs of widths u, v. Summing the pairings lets the second pair sit anywhere relative to the first, until the strip between them becomes a retained w. That range is c(u)+c(v), where c is the strip length the w legs see. So

    m₂ = FP∫₀^∞ c(s) f(s) ds + 2κ.                                                    (3)

2κ is where three χ's meet. (3) is BI-TEST's z. New here: its one-line proof, and that it holds at finite stubs, because a retained weight-zero leg sees only leading coordinate sizes (ARGUED).

From SWY's maps, exactly, with A₀=4α²:

| Region | x | c |
|---|---|---|
| χχ sewn | 2 ln[(A₀+q)/(A₀−q)] | 2 ln α, constant |
| w strip sewn | ln[(A₀+q)²/(4A₀q)] | ln[(A₀−q)²/(16q)] |
| three χ's, sewn | blob size √(1−t) | – |

The quartic vertices in between are free. I tried two at each α:

| α, vertex | M2 | p | e | 2κ |
|---|---|---|---|---|
| 2.5, a | 1.15284 | −1.20708 | −1.83258 | 0.52734 |
| 2.5, b | 1.38052 | −1.00058 | −1.83258 | 0.54851 |
| 7, a | −1.04941 | −5.50911 | −3.89182 | 0.56788 |
| 7, b | −0.84689 | −5.33237 | −3.89182 | 0.59366 |

Here p=FP∫cf−2 ln α and e=−2 ln α. Integrating the six-leg disc with cutoffs gives the same M2 to 10⁻⁴. A three-dimensional quadrature with a smoothed f matches (3) to 10⁻⁵. κ agrees between a boundary integral and a cutoff integral, for cyclic weights and for BI-TEST's (NUMERICAL).

## 4. A section with A≠0

**J₁ in the same section.** For J≠0,

    J₁ = J(FP∫cf − 2 ln α) + corner.                                                  (4)

D402's −2J ln α is the same coupling with w already in physical normalisation. Used beside a coincident-background m₂ it leaves a misfit: 0.39 at α=2.5 and −1.01 at α=7, for a=2.49. With (4), the vertex part plus the sewn part of the m₂ change cancels AJ₁ at both stub sizes.

**The A² part.** I computed the {ξ¹,ξ¹,w̄,w}, {χχ,ξ¹,w̄,w} and {χχ,χχ,w̄,w} correlators, with the χ pairs at finite size and both w legs raised.

- All three give the same kernel, coth(τ/2)dS, as in [XI-WALL](XI-WALL.md) (1). The pair correlators reach it linearly in the pair size.
- In m₂+AJ₁+A²v they enter as 1−2+1. What is left falls from 2×10⁻⁵ to 7×10⁻⁷ as the pairs shrink from 0.04 to 0.01. So v needn't vanish, but it drops out point by point.

**Not computed:** the corners ξ¹χχ and χ⁴→ξ¹, which give the corner term in (4) and the pure-sector B; and other picture choices on w.

## 5. What c_half sees

[D402 TRANSPORT](../d402/TRANSPORT.md) (3)–(4) and [D394](../d394/RESCALING.md) (6) have the M2, q_H and p rows. They don't list the two-photon term e or the photon-dressed Yukawas y_F, and say contact terms must be added. Without them F(4) moves by −24ρ under w→(1+ρε)w, which is the size of a stub length. With them (PROVED by Gamma moments, scalar class only) every rescaling of w, χ, λ and μ drops out. Given the two protected rows, the same-source part is

    L = 3(m_H+y_H) − 12M2 − 6p − 2e − 2y_F,     c_half ∋ (4/15π²) L.                   (5)

Here m_H is the log-measure slope and y_H, y_F sum over the eight Yukawas. The coefficients 12, 6 and 2 agree with [MAP-CALIBRATION](MAP-CALIBRATION.md)'s table.

- **M2 alone** gives −(16/5π²)M2: −0.37, −0.45, +0.34, +0.28 in the four sections.
- **All rows**, with BI-LAMBDA's fermion numbers: L=−0.001 in both of its long-stub sections, from M2 pieces of 135 and 155. NUMERICAL, and it repeats BI-LAMBDA's result in other variables. It inherits that report's inputs.
- q_H drops out of (5).

**Do the candidates agree?** TRANSPORT (4) with e and y_F added is (5). [COMMON-DENSITY](COMMON-DENSITY.md)'s t_χ/2−D′ is **a different invariant**. With its ε₂ term it is −Δ(y_F+3p+e), where Δ means θ-dressed photon minus bare photon. M2 isn't in it. So no value of M2 can settle that one.

## Strongest objection

The zero in (2) is nearly built in. M2 and p contain the same ∫cf, and κ is the same blob in both places. The numbers test the counting of ranges, not string field theory afresh. That κ is the same on the mixed disc and for a distant probe comes from [BLIND-GAUGE](BLIND-GAUGE.md), not from here. I also took from the spectrum that two photons have no connected term at zero momentum.

## What this rules out

- The six-leg disc {w̄,w,χ⁴} as a separate source of c_half, given (2).
- Reading −2J ln α, or any single tree row, as a physical shift.

**Best next calculation.** Δ(y_F+3p+e): the {w̄,w,F,χχ}, {w̄,w,F,F} and photon-Yukawa discs, with the photon once bare and once dressed by θ⁴, in one section. It decides the invariant M2 can't reach.

**Leaves open.** Does the ξ¹χχ corner change only κ, as it does on the D(-1) alone? Is the massless point of the stretched string the same for a θ-dressed photon?
