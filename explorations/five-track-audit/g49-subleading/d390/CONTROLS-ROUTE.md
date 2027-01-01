# D390: c_half from protected rows, without the dilaton Ward identity

> **Reviewed 1 January 2027: WEAKENED.** [REVIEW-CONTROLS](REVIEW-CONTROLS.md) confirms the rows, the list of vertices, the two protected inputs, both halves of c=0 and the definition of c_half. Two things below are wrong.
> - **FALSE: "θ-dependent legs are not needed" (§1) and the matching line under "What this rules out".** They cancel only if the error has the shape r. A photon dressed with four θ can also have an error of shape 1/r, and its own pair terms. The correct formula is 3c_half/m₂ = L + 6ρ₁ − 3ρ₀ + I, with I = −d′ + (40/3)ε₁ − (17/3)ε₂. [COMMON-DENSITY](COMMON-DENSITY.md) (5) finds the same d′ separately.
> - **Wrong source for L=0.** D345's zero-flux annulus isn't enough. It needs D347's cylinder with flux and eight λ, which is CONDITIONAL.
>
> **Corrected statement:** c_half=0 follows from H1, H2 with I=0, and any four of the five controls. I=0 is argued, not calculated.
>
> **L=0 has a blind repeat.** [BLIND-SLOPES](../d392/BLIND-SLOPES.md) finds all three slopes zero from the cylinder with flux, without seeing any report here. It rests on a Ward identity it derived from the algebra and tested on the light modes. One caveat: if the string vertices rescale F by (1+bχ²) or the measure by (1+cχ²), L shifts by an amount proportional to c−2b. [MAP-CALIBRATION](MAP-CALIBRATION.md) now finds that this shift, and the ones [D395](../d395/CALIBRATION.md) adds, cancel. That is CONDITIONAL on one-loop background independence at fixed separation (BI), which is assumed.
> **So the route needs more than H1.** It needs H1 with the genus powers of g_B, BI, and I=0. Polynomial vertices alone are not enough.

1 January 2027. Claude Opus 5.6, task "routeb". No specialist and no second agent has checked this. Script: `check_controls_route.py` (3 s).
Opened: [ONSHELL](../d367-onshell/ONSHELL.md) and its [REFEREE](../d367-onshell/REFEREE.md); D309, D312, D313, D315, D347, [D348 RR-DISK](../d348/RR-DISK.md); the D390 notes; LSWY [1503.02077](https://arxiv.org/abs/1503.02077) §§3.1–3.3; Bachas–Bain–Green [hep-th/9903210](https://arxiv.org/abs/hep-th/9903210) §§1, 3; Maccaferri–Vošmera [2103.04921](https://arxiv.org/abs/2103.04921) (4.18)–(4.21).

**Deciding rule.** c=0 needs the same value from separate picture-changer charts at real momentum, with no 1/Q. A non-zero c needs a real, chart-independent constant.

## Verdict

- **c=0.** D390 alone does not settle it: its real waves are NSNS only. D348 already had the axion half. Both are on-shell and agree. I recomputed the NSNS half in three charts.
- **Within polynomial vertices, c_half=0 is over-determined.** There are five separate zeros, and any four force it. The referee's −2c/3 is closed.
- **The physical statement stays CONDITIONAL** on H1 and H2 below. A counterexample that passes every control still exists, but it is not a term in string perturbation theory.
- It does not use D379's comparison, E or the two-dilaton amplitude. One input (D²RF²) uses a related soft-scalar argument and can be dropped.

## 1. The number c

**Which leg.** Use the component of R² with one bottom scalar (no θ) and one top scalar (θ⁸), and of D²RF² with one bottom scalar and two θ⁴ photons. The bottom scalar is the mix of dilaton and axion that couples to e^{2πiτ}. At the lowest derivative order it has no spare momentum, so c is the disc {bottom scalar, w, w†} at Q=α′k_⊥²→0, divided by its bare disc. It is the same disc in both rows.

**NSNS, recomputed.** I built a Wick engine for {wave, w, w†} with null momentum, one component along the D3 and one across. For each polarisation transverse to the momentum, along the brane or not, in units α′/8:

| Chart | Integral over the wave position |
|---|---|
| A: both changers on the wave | ½πQ H(Q) |
| B, C: one on w, one on either half of the wave | ½πQ H(Q) ± i |

H(Q)=Γ((1−Q)/2)/(√π Γ(1−Q/2)). NUMERICAL, 2 parts in 10³, two momenta, four directions. Three results:

- **The ratio to the bare disc is g_B w̄w Q H(Q)/(8π) for every transverse polarisation.** This extends ONE-DIRECTION (3) and agrees with D313. It is analytic at Q=0, so the direction of the limit does not matter.
- **The ±i is the ξ¹ exchange.** Factorising SWY's quartic and the two-mark exchange fixes that exchange as ±i w̄w/(2π). The leftover times the bare mark is exactly that size and phase. Chart B has no 1/δ² to drop, so this tests EXCEPTIONAL-J2 and the finite-part rule independently. Its sign I take from chart independence.

**Axion.** D348 (3)–(4): one changer on w, integrand constant × sin(θ/2)^(−Q), same ratio. It has no singular edge, so **no subtraction is made**. I read this and did not recompute it. [AXION-WARD](AXION-WARD.md) §4(b) finds the same coefficient from the classical field.

**Section.** By [SAME-SCALE](SAME-SCALE.md) (1), a change of wall adds X·∂S. At h=0 there is no w̄w term to shift. The first effect is on χ²w̄w, one power of g_B later. MU-SEAM's annulus is later too. So c=0 in every section covered by that theorem.

**θ-dependent legs are not needed.** Give the top scalar an error c_T and each top photon d_F. D²RF² can be read in two components, so c_T=c+2d_F. Then c_T and d_F cancel from c_half (PROVED as algebra). Only the bottom leg matters.

## 2. Five controls, four unknowns

Write rows as y_n=(p₀+np₁+n²p₂)/(n+1), c_half in units m₂=16/(5√π), and L=p₀−p₁+p₂. Let ρ₀, ρ₁ be the half-orders of R² and D²RF². Exactly,

    3c_half/m₂ = 2p₂ + 4ρ₁ − ρ₀ − 2c = L + 6ρ₁ − 3ρ₀.                     (1)

Minimal sets that force zero: {R², D²RF², L}; {R², D²RF², p₂, c}; {R², p₂, L, c}; {D²RF², p₂, L, c}. **Any one control can be dropped.**

With p₂=L=c=0 alone, **c_half/m₂=ρ₀=ρ₁**: the three amplitudes share one number, the w̄w term of the density. One protected row then finishes.

| Input | Status | Source |
|---|---|---|
| ρ₀=0 | KNOWN | LSWY (3.16). Separately by dualities, Re log η, BBG (1.5), which they call conjectured and give for trivial normal bundle |
| ρ₁=0 | KNOWN, LSWY only | (3.8), (3.11) |
| c=0 | NUMERICAL, closed form | §1 |
| p₂=0 | CONDITIONAL | §3 |
| L=0 | CONDITIONAL | D345 §1 (pointwise zero annulus), D347 GEOMETRY. L contains only terms of order g_B⁰ at fixed separation, which are what the one-loop cylinder sees |
| H1: polynomial vertices, integer powers of g_B | CONDITIONAL | §4 |
| H2: all three hard amplitudes sample one light density, up to the leg factors above, in one subtraction | CONDITIONAL | D315 §3, D367 SOURCE §§1, 3 |

**Statement.** c_half=0 follows from H1, H2 and any four of the five.

## 3. What is left

**p₂.** It is the |F|³/g_B term in the energy of the dissolved instanton. Central charges give the gap 2b²/(1+b²), which is even in b. This needs (i) one bound state at the BPS mass and (ii) the light action's saddle equal to that energy. Maccaferri–Vošmera checked (ii) from string fields only to quartic order, not at the sextic. On discs: E=0, because the flux splits the two NS masses by opposite arctangents; B+2C has never been computed from W⁶ and W⁴F. Firm, not proved, and unrelated to the dilaton identity. The first set in §2 does not use it.

**Photon-special contacts.**

- A piece with j photons and d units of light legs is of order y^(X−j/2−d/4), and c_half needs −1/2. With no light legs and even j the order is an integer. So ε√g_B(F·F)²/g_B² would need Euler number 3/2. **Excluded by the count**, including surfaces sewn with D3 or bulk lines, since sewing preserves (1) of [LEDGER](LEDGER.md).
- D⁴F⁴ has degree 8: four from δ⁸(Q), one per photon, so four constant dotted fluxes, which have one invariant. A cancelled pole keeps its degree, so it cannot change the order.
- Half-order vertices therefore have at most two photons: W⁴F, W²χ²F, WμλF, W²F² and partners. W²F² is the E term. LEDGER §5 finds its disc starts at D⁶F⁴, and its stub constant is a change of variable of w. **D²RF² also sees E**, with weight 3, so it is not special to four photons.

**D⁴RF² and D²R².** Any eigenvalue equation forbids 1/√y (PROVED), and eigenvalue ¾ gives 3/(16πy). Each row brings new unknowns, so **neither constrains c_half now**. One piece is clean: the |k₁+k₂|²_⊥ part of D²R², in the n=0 terms a₁r+br³+c₁r²h+c₂rh²+c₃h, must obey

    3a₁ + (9/2)b + 12c₁ + 120c₂ + 24c₃ + 6c + 48β + 6γ + J = 0.            (2)

Here β, γ correct the map to physical position, and J is the pure D(-1) disc with both waves. Equation (2) is independent of R² and invariant under changes of w and χ. It would test the density once b, c₁, γ and J are known. The other parts need momentum slopes of {wave, W⁴}, not computed.

**Soft order, disconnected pieces.** No soft limit is taken: the local term is read at generic momenta and c(Q) is analytic. Neutral D3-only pieces divide out. Goldstino transport enters only through H2 and the one Ward identity in D²RF².

## 4. Trying to break it

1. **Inside the polynomial class:** the change must be proportional to n(n−1), so p₂≠0 and L=2p₂ at once. The BPS energy and the cylinder would both have to fail, in that ratio.
2. **χ² log(χ²/(g_B w̄w))**, the referee's case: at fixed separation it is order g_B⁰ times log g_B, so the exact annulus excludes it. CONDITIONAL on using the annulus.
3. **A smooth factor 1+√g_B φ(r), r=√a w̄w, φ supported in 0.3<r<3.9. This works.** I chose φ to pass R², D²RF² and the four moments that D²R² and D⁴RF² can see. It is exponentially small at fixed separation and at large flux, and gives any c_half. It extends D347's and D368's models. Finitely many rows can never exclude it.

**What excludes case 3.** Each string diagram gives a polynomial in w, χ and F, with an integer power of g_B. A flat function of √g_B w̄w is never generated. At half-order the only other source of non-polynomial terms is a massless D3 line. Each line ends where the D(-1) absorbs its momentum and costs ∫d⁴k/k², which converges at small k. A bulk line to a D3 tadpole costs ∫d⁶k/k². So there is no logarithm, by power count; D370's explicit loop agrees. The light strips are kept in the integral. Hence H1 is the statement that c_half means the coefficient in string perturbation theory with SWY's retained modes, plus the usual exchange of expansion and integral.

**Smallest input allowing a non-zero value**

| What fails | c_half/m₂ |
|---|---|
| two of the five controls | equation (1) |
| a mismatch e₂ in the four-photon amplitude only (H2) | e₂ |
| a non-polynomial density φ (H1) | ⟨φ⟩₂/m₂, the four-photon moment, when φ passes the two rows |

I found no evidence for any of them.

## 5. Is it independent of the dilaton route?

- **c=0** uses one mark on the W² disc. Its zero-momentum version is y∂_y acting on a massless w, which is one small piece of the dilaton route. The evidence here is the real wave.
- **LSWY's rows** read δτδτ̄ amplitudes as ∂_τ∂_τ̄ of a coefficient. That is the same principle D379 needs, applied to other amplitudes. So {R², D²RF², L} is not wholly independent.
- **{R² from BBG, p₂, L, c}** avoids it. It rests on dualities, a BPS mass, a cylinder and one on-shell disc.
- Shared by both routes: H1 and the same light density.

## What this rules out

The closed-leg number, θ-dependent legs, and a pure photon contact as sources of c_half. Also any single wrong control.

**Strongest objection.** H2. Three amplitudes at different momenta are assumed to read one density after massless subtraction. That is supported by effective-theory counting, not by a string field theory proof. The over-determination tests the controls, not H1 or H2.

**Best next calculation.** B+2C from the W⁶ and W⁴F discs in one section. It is the only control never computed on a worldsheet, and it would test the common density where the controls are weakest.

**Leaves open.** Can the sewn amplitude at generic momenta be shown to read the same light density for two gravitons and for four photons?
