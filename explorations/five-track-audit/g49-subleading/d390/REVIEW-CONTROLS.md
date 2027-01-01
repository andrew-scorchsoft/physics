# D390: hostile review of CONTROLS-ROUTE

1 January 2027. Claude Opus 5.6, task "breakroute". No specialist has checked this. Script: `check_review_controls.py` (2 s), all code my own.
Opened: [CONTROLS-ROUTE](CONTROLS-ROUTE.md) and its script; SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2, 3, App. A, B; LSWY [1503.02077](https://arxiv.org/abs/1503.02077) §§2.4–3.3; D309, D315, D345 ANNULUS and README, D347 GEOMETRY and README, D348 RR-DISK, ONSHELL and its referee. I opened [COMMON-DENSITY](COMMON-DENSITY.md) only after deriving §1. H2 was left to that note.

**Deciding rule.** BROKEN: a polynomial half-order term allowed by symmetry, with a known non-zero value, that the five controls miss. WEAKENED: such a term exists, but its value is undecided or is zero for a reason the note does not give, or a cited input does not do its job. SURVIVED: neither.

## Verdict: WEAKENED

- **One claim is FALSE.** "θ-dependent legs are not needed; only the bottom leg matters; PROVED as algebra." This holds for one shape of leg error only. Another shape passes all five controls and leaves c_half≠0, with polynomial vertices (§1).
- **One input is cited wrongly.** L=0 does not follow from the "pointwise zero annulus" of D345 §1. It needs the cylinder with flux and eight λ (§2).
- **Both gaps have the same repair.** The missing number is fixed by the same separated cylinder, with the θ-dressed photons in place (§3). I expect zero, CONDITIONAL.
- **The rest held:** rows, vertex list, both halves of c, LSWY's zeros, and the definition of c_half.

I found no evidence for a non-zero c_half.

## 1. The missed leg

Each hard row has photons dressed with θ⁴ ("top") and bare ones ("bottom"). The note gives a top photon one relative error, d_F r. But {photon, W²χ²} and {photon, Wμλ} have the other shape, d′/r. Top photons may also have their own pair terms: ε₁ for a mixed pair, ε₂ for a top–top pair. I set the same errors on closed legs to zero, because the pure D(−1) disc is exactly translation invariant. Impose that both readings of D²RF² agree. Then (PROVED, algebra)

    3c_half/m₂ = L + 6ρ₁ − 3ρ₀ + I = 2p₂ + 4ρ₁ − ρ₀ − 2c + I,
    I = −d′ + (40/3)ε₁ − (17/3)ε₂.                                                (1)

- d_F and c_T do cancel, as the note says. I does not.
- **Countermodel.** Set A–F, c and the pair terms to zero, and d_F=−d′/2. All five controls vanish, yet **c_half/m₂=−d′/3**. Vertices are polynomial with integer powers of g_B.
- **I is physical.** The change w→(1+βF_top)w shifts (d_F, d′, ε₁, ε₂) by β(−2, 1, ½, 1). I does not move.
- COMMON-DENSITY (5) has the same −D′/3, found separately.

So "c_half=0 follows from H1, H2 and any four of five" is true only if H2 includes I=0. The note's line that it rules out θ-dependent legs must go.

## 2. What the cylinder constrains

At fixed separation h, D, E and F are the terms of order g_B⁰. Let S_n be the relative slope in h after the eight λ integrals, for n pairs of bottom photons. For every allowed vertex, including the fermion ones,

    L = 3(5S₀ − 7S₁ + 3S₂)   (units 4π^(3/2)).                                     (2)

**PROVED** for this class, and it agrees with D315. So L is the right object, and given H1 the light region is not needed.

| Cylinder | Fixes |
|---|---|
| Zero flux, no λ: zero at every distance | nothing in L by itself |
| Zero flux, eight λ: D345 §1 | S₀=0, so F=0. Leaves L=−2D+2E |
| Flux and eight λ: D347 GEOMETRY (1), (6) | S₀=S₁=S₂=0, so L=0 |

- D≠0 alone passes the first two rows with L=−2D.
- D347's last step is easy to confirm. The flux kernel is exactly sinh²(ℓ arctan b)/ℓ² up to terms of order e^(−πℓ), so there is no relative h¹.
- Everything then rests on D347's translation Ward identity for the λ dependence, and on the geometric λ, F and χ being the string field theory ones. I did not rederive that identity.
- **L=0 stays CONDITIONAL, but on D347, not D345 §1.**

## 3. The same cylinder fixes I

Let S* be the slope with two photons dressed by θ⁴. Then (PROVED, algebra)

    I = 9(S₂*−S₂) − (21/2)(S₁*−S₁),                                                (3)
    3c_half/m₂ = 15S₀ − (21/2)(S₁+S₁*) + 9S₂* + 6ρ₁ − 3ρ₀.                         (4)

Each slope in (4) belongs to an actual hard amplitude: R², the two readings of D²RF², and the ++−− photons. This is the right replacement for L.

**Why S*=S (ARGUED).** At h>0 the separated cylinder has no boundary-changing operators and no off-shell w. Its external states are on shell. The θ current on the D(−1) edge can be moved to the D3 edge. That edge preserves it, so it meets only the photons. Four steps turn a top photon into a bottom one. SWY's warning below (2.12) about off-shell legs does not apply here. The argument still needs:

- no boundary term from moving the picture changers as the tube becomes long;
- the order g_B⁰ part of the light integral to equal this cylinder, as §2 also assumes.

This is firmer than arguing disc by disc for W²χ²F, where w is off shell.

## 4. What survived

**Rows and vertices.** I recomputed the rows for n=0, 1, 2 by direct quadrature. I then listed every surface with P=X−j/2−d/4=−½ by charge, spin and SU(4) centre. There are 23 field contents, all in A–F, including fermion bilinears, four-fermion terms and ξ¹. Cases worth showing:

| Candidate | Result |
|---|---|
| Three photons with light legs | too small |
| χμ̄μF | zero: a dotted triplet with no dotted partner |
| Annulus with one photon | zero, same reason |
| W²F² | only W₀ F·F at the target degree; the antisymmetric triplet cancels |
| Two legs joined: two closed, or closed and photon | cost a whole power of g_B |
| Photon turned into a D3 scalar by θ², coupling χ·φ W² | allowed at P=−¼ each, but bottom legs absorb no θ, so each top photon must take all four |
| W⁴F with extra photon momentum | higher degree |

**LSWY.**

- *Legs.* Powers of g_B in external states are single powers in every row, so they drop out of the ratio. Momentum degree fixes the power of α′, so changing frame cannot create a half order.
- *Logarithms.* They come from F⁴ and RF², which have no charge-one part. None reaches p⁴ or p⁶ at charge one.
- *Is D²RF² protected?* The component with δτ δτ̄ has degree 16 in the odd variables. F-terms have 8 or the conjugate, and the D-term starts at p⁸. So R² (p⁴) and D²RF² (p⁶) are protected and D⁴F⁴ is not. PROVED as counting, given LSWY's list of supervertices.
- *Robustness.* ρ₀=ρ₁=0 does not need their exact factorisation list. Any closed linear system with integer-power sources forbids y^(−1/2) at charge one. A half-power source first appears at p⁸.
- This uses LSWY's step from a soft scalar to a τ derivative, as the note says.

**c=0.**

- *Dilaton half.* I put both picture changers on w and w†, a fourth chart. It gives the integrand of chart A at once: per direction ½πQH(Q), with no ±i left over. The 1/δ² at the D(−1) edge still needs a symmetric cut.
- *Axion half, recomputed.* The four spin fields are fixed by SU(2)×SU(2). Antisymmetry of the currents, continued through the D(−1) arc, fixes the relative sign. The integrand is constant × sin(φ/2)^(−Q), finite at both ends. The value is g_B Q H/(8π), including D348's factor ¼. The opposite sign would give a pole at the D3 edge.
- So the axion half has no ambiguity. c=0 is solid at coincidence. **NUMERICAL plus closed form.**

**Definition.** SWY's chain of factors gives 3·2⁵π⁴/(4!)², as printed in (3.14). Also a=g_B/(16π³), the radial weight is W₀⁶ and m₂=16/(5√π). This is D379's c_half, at fixed Einstein scale, without dividing by a corrected vacuum.

## 5. Smaller points

- p₂=0 from the dissolved-instanton energy concerns one sign of flux, that is bottom photons. It does not see I either.
- "Over-determined, five separate zeros" overstates it. Three share the light density, two share LSWY's soft step, and none sees I.
- The smooth countermodel in §4(3) of the note stands. H1 is still the larger assumption.

## Corrected statement

c_half=0 follows from H1, H2 **with I=0**, and any four of the five. Or it follows from H1, ρ₀=ρ₁=0 and zero for the combination of slopes in (4). Every item marked conditional stays so.

**What this rules out.** The five controls alone, even with polynomial vertices, as a proof. Also a missed light-field monomial, a frame-dependent half power from the legs, and the axion half of c as sources of c_half.

**Strongest remaining doubt.** The flux-dependent, eight-λ cylinder with real top photons. Both L and I rest on it, and it has only been argued from Ward identities. Its identification with the order g_B⁰ part of the string field theory integral is assumed.

**Best next calculation.** S₁*−S₁ directly: the separated cylinder with two photons, eight λ and eight θ, in its light-string limit. That tests d′ and ε₂ together, on shell. It needs no boundary-changing operators.

**Leaves open.** Is the relative slope in separation the same for θ-dressed and bare photons once eight λ are inserted? Can D347's translation identity be derived for the string field theory modes rather than the geometric ones?
