# The √g_B term of the charge-one R² coupling, read where no string is light

2 January 2027. Claude Opus 5.6, lane C. Not checked by a specialist or second agent. Script: `check_micro_curvature.py` (2 s).

**Starting note.** Closest earlier work: [D430](../d430/LOCAL-GRAVITON.md) (stopped at the joint collision), [D367 RESPONSE](../d367/RESPONSE.md) §3 (named the missing |f| number), [D391 REVERSE](../d391/REVERSE.md) and [its review](../d391/REVIEW-COUNT.md) (state count), [D390 CYLINDER pages and REVIEW-CONTROLS](../d390/REVIEW-CONTROLS.md). Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2–3. No literature search, so no priority claimed.

## Verdict

**The relative √g_B coefficient is zero, CONDITIONAL on A1–A4 in §5.** It uses no S-duality, no LSWY row, no M5 loop and no light-field Ward identity. The joint collision is avoided, not evaluated.

What is added:

- one formula for the coefficient in terms of three numbers, each from a regime without light stretched strings;
- the |f| number that D367 left open: zero, given a supersymmetric dissolved state;
- a parameter-free test of that step: the dissolved state gives 16/(π⁴y²), SWY's full light integral.

## 1. What each outcome would look like

Put f=2πα′F for a constant dotted D3 flux. Let r=w̄w, h=χ², a=g/(16π³), y=1/g.

| Outcome | Signature |
|---|---|
| Zero | the three numbers L, k₁, k₃ below all vanish, closed legs included |
| Nonzero | an \|f\| term in a zero-mode norm, in the dissolved annulus or in a closed one-point function; an \|f\|³/g energy; or a slope in h at fixed separation |
| Undecided | the vertices aren't polynomial, so these regimes don't fix the coefficient |

## 2. The four contributions

| Item | Result |
|---|---|
| (iii) both gravitons on one disc | Costs a whole power of g. Absent at √g. Adding w, w̄ only raises the cost. **PROVED by counting**, if the vertices are finite |
| (ii) one graviton with w, w̄ | One number c_m per leg, multiplying g r. Kept inside the total response |
| (i) cylinder, measure, sextic discs | Weight and genus leave g r, h, h²r, g h r², g²r³, and their flux and fermion partners |
| (iv) collisions of w and w̄ | They only set the size of those vertex coefficients. No single one is needed below |

The list in (i) is finite because a surface with n mixed pairs carries at least g^(n−1). Pure D(−1) discs are flat in χ. The fermion terms are in [ONSHELL](../d367-onshell/ONSHELL.md).

## 3. Three numbers fix the coefficient

ONSHELL proved that every such vertex gives a row y_n=(p₀+np₁+n²p₂)/(n+1), in units m_n√g, for 2n flux insertions. The R² term is y₀=p₀. Three limits read the same p's:

- **Fixed flux, g→0.** The instanton dissolves. Charged modes have mass of order |f|. The response contains only |f|³/g, |f| and g/|f|, with k₃=p₂ and k₁=p₁.
- **Fixed separation, g→0.** The cylinder gives L=p₀−p₁+p₂.

Hence, **PROVED as algebra**,

    ρ₀ = L + k₁ − k₃,     2ρ₁ = L + 2k₁,     3c_half/m₂ = L + 3k₁ + 3k₃.          (1)

ρ₀ is the R² coefficient, ρ₁ that of D²RF². Previously ρ₀ and ρ₁ came from duality or LSWY. Closed-leg terms g r and h fit the same class, so (1) also holds for the whole R² amplitude with its legs. The last formula still needs D390's common density and its I=0.

## 4. The numbers

**k₃=0. KNOWN input.** The binding energy is 2πy·2f²/(1+f²), even in f. This assumes the tree state saturates its BPS mass.

**k₁, vacuum part.** At f≠0 the only zero modes are four x and eight θ. The U(1) is Higgsed, so there is no ghost zero mode. Suppose the annulus of the dissolved state, less that of the fluxed D3, vanishes. Then SWY's own argument for (2.13) and (2.18) fixes the measure from tree norms alone:

    dμ = (1/16C²) d⁴x̃ d⁸θ̃/(2π)²,     C=π³y.                                       (2)

- **Test at f→0 (PROVED, exact).** With SWY's conversions (2.11), (2) gives 16/(π⁴y²). SWY's light integral (2.26) gives the same at every flux, after removing e^(F²/4a). Nothing was fitted. An extra ghost pair would spoil the power of y.
- **Finite f.** The supersymmetry algebra, rebuilt numerically as 32×32 matrices, gives kinetic mass M₀, independent of f, and goldstino norm 2M₀/(1+f²). D391 has the same two facts. So

      one-loop factor = (1+f²)⁴.                                                    (3)

  It is even: **k₁=0**.
- These norms are disc two-point functions, so no short dual circle is needed, unlike D391.
- **A constant factor 1+β√g** passed D391's count. Here it is excluded: at fixed f, string loops around one isolated state give integer powers of g.

**Why the annulus should vanish (ARGUED).** T-dualise the six common transverse directions. The dissolved state becomes a 6D vacuum with eight supercharges. Each massive level of a 6D (1,0) theory has equal numbers of bosons and fermions. So the integrand vanishes level by level. The one escape is a difference in continuum densities along the D3, a total derivative. For a self-dual field the leading candidates fall faster than 1/x³, so they leave no surface term. I counted this; I didn't compute it.

**k₁, closed legs.** On the dissolved state the bottom scalar's one-point function is a τ derivative of the on-shell action, hence even in f. Mixing with the D3 photon starts at f². The graviton follows by moving four undotted charges onto the θ modes. These charges are kept by the fluxed D3 and broken by the instanton. All of it is on shell, with no boundary-changing operators, so D430's endpoint defects can't arise. The legs therefore add no |f| term. This agrees with D390's separate c=0.

**L=0. CONDITIONAL input.** From the fluxed cylinder with eight λ: [D347](../d347/GEOMETRY.md), and [BLIND-SLOPES](../d392/BLIND-SLOPES.md), which repeated it blind. At fixed χ a closed leg on the cylinder costs a full g, and the pure D(−1) disc depends on χ only through a phase. So legs add nothing to L.

Equation (1) then gives **zero for the full R² coefficient at relative √g_B**.

**All charges, leading term only.** Take one bound state per charge n, wound d times. The same norms give 16σ₋₁(k)/(π⁴y²k²). That is the measure in [GG-ABSOLUTE](../d381/GG-ABSOLUTE.md). The √g statement isn't shown for k>1: several instantons can separate.

## 5. What is assumed

| | Assumption | Status |
|---|---|---|
| **A1** | One set of string vertices is analytic in the light fields, has integer powers of g, and covers both limits and the crossover \|χ\|~y^(−1/4) | **First unsupported step** |
| A2 | The dissolved state is a boundary theory with eight supercharges, and its relative annulus has no surface term in the continuum | ARGUED. Tested only at f→0 |
| A3 | The cylinder's λ identity, and one-loop background independence at fixed separation | CONDITIONAL, D347 and D390 |
| A4 | The undotted D3 supersymmetry acts on the integrated amplitude with no boundary defect, so all components of R² agree | ARGUED in D390. Weaker than demanding it for each vertex |

**Why A1 is the real gap.** Take the density factor 1+√g φ, with φ=√a r e^(−ar²). It has integer powers of g both at fixed separation and at fixed flux. It gives L=k₁=k₃=0. Yet ρ₀=1/(2√π) in units where g is scaled out. So the two limits can't exclude it. Genus counting can: its expansion contains g³r⁵, and a surface with five mixed pairs needs at least g⁴. But that uses polynomial vertices. The simultaneous w–w̄ collision, picture-changing faces and ξ¹ exchange now enter only through this one question: do they produce analytic vertices once light strips are kept? For example r log(h/(g r)) must be absent. [D367 BOUNDARY](../d367/BOUNDARY.md) §4 finds none by graph counting. Nobody has a bound.

## 6. Routes not used

- **A supersymmetric-deformation argument** was already done in D367 and D369. It needs the quantum master equation for the string measure. Formula (1) doesn't.
- **A D3 on T⁴ with a D(−1).** The unmarked annulus vanishes at every modulus, so it says nothing about the g r term. One dissolved D0 on one D4 isn't T-dual to a flat brane.

## What this rules out

- A √g term from a flux-dependent collective measure, or from closed legs on the dissolved state.
- D367's pure |f| counterexample r−1/(2r), given A2. It has k₁=1.
- A constant factor 1+β√g, given ordinary perturbation theory at fixed flux.

It doesn't rule out a non-analytic crossover term. Nothing here is observable.

**Strongest objection.** A2 is where supersymmetry does the work. A surface term of order |f| would be exactly the missing number. The check at f→0 can't see it.

**Smallest outstanding calculation.** The |f| term of the dissolved annulus, from the mixed annulus with one on-shell w, w̄ pair plus the order-|f| mass shifts, all with the same vertices. A nonzero sum gives the √g term directly, through (1).

## Leaves open

- Do the one-pair annulus and its tree partners add up to zero at order |f|, as 6D supersymmetry says?
- Can one prove that vertices with light strips kept are analytic when w and w̄ collide?
- For k>1, does flux leave only isolated dissolved states, so that the same argument works?
