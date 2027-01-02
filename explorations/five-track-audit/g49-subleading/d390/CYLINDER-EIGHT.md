# D390: the cylinder with eight λ

1 January 2027. Claude Opus 5.6, task "cyl8". No specialist and no fresh agent has checked this.
Scripts: `check_cylinder_eight.py` (about a minute), `long_cylinder_eight.py` (integrals), correlators from `cyl_engine.py`.
Opened: [CYLINDER](CYLINDER.md), [LOCAL-IDENTITY](LOCAL-IDENTITY.md), [its review](REVIEW-LOCAL-IDENTITY.md), [FULL-NECK](FULL-NECK.md), [REVIEW-CONTROLS](REVIEW-CONTROLS.md) §§1–3, and in part D395 MOMENT-DIAGNOSTIC and [D347 GEOMETRY](../d347/GEOMETRY.md).

> **Correction, 2 January 2027: the percentages on this page and in its review don't test the size of ΔS₁.** They compare against one fixed order of the λ lines. The D(−1) state needs an average over 16 orders, and most of that yardstick cancels in it ([LIGHT-SIDE](LIGHT-SIDE.md), [review](REVIEW-LIGHT-SIDE.md)). At X=3.4 the averaged bare density is about 3·10⁻⁴ of the fixed-order one. Also, at g_B=1 only about one part in 20 million of the physical strip has X below 6. So "0.2%" and "13%" below are checks of identities in one order, and give no useful bound. The written argument isn't affected.

> **Reviewed by a fresh agent told to break it ([REVIEW-CYLINDER-EIGHT](REVIEW-CYLINDER-EIGHT.md)).** ΔS₁=0 survives for the whole strip at fixed χ²>0, and stays CONDITIONAL.
> - **Stronger numbers.** A test that needs neither the noisy long strip nor small χ² finds the dressed and bare photons equal with eight λ, to 0.2% of the terms that cancel. It covers X≤3.4, one S and one λ order, and uses this page's code. It replaces "UNDECIDED" below for four θ and for two tops.
> - **The main gap is the cut.** Stop the strip at X=3.4 and the two differ by 13% at χ²=0. Nobody has shown that the light strings put back exactly what is missing.
> - **Too strong below.** "PROVED" for θ landing on photons is a GAP: the step it relies on is FALSE when a raised θ meets the bottom photon. The review argues a repair.
> - **Wrong below.** The e^(2.2X) growth isn't real: the largest rate found is e^X. The X³ reason at the short end is wrong too, though the conclusion holds. So gap 1 is smaller than stated.
>
> The [edge test](edge_test/REPORT.md) finds equal cuts and a closed form for the end term. [LIGHT-SIDE](LIGHT-SIDE.md) then finds that the light strings add nothing and the move between picture-changer positions removes it, with one photon and six λ. With eight λ that move is UNDECIDED.

## Verdict

**The argument gives ΔS₁=0. The integrated numbers are consistent with that, but are too noisy to meet my own criteria.**

| | Verdict |
|---|---|
| Written argument (§A) | ΔS₁=0, **CONDITIONAL** on the three items in "Gaps". Not refereed |
| Integrated numbers (§B) | **UNDECIDED** for four θ on the edge, for two tops, and for one θ at h=3 |
| One photon, six λ | The earlier 1–20% disagreement is explained and gone (NUMERICAL) |

This is not c_half=0. It meets no breakthrough bar, and nothing here is observable.

## Criteria, saved before the integrated numbers

r(h)=A_top/(R·A_bottom)−1 after the X and photon integrals. R is the disc constant, never fitted.

- **ZERO:** |r| below 3 standard errors at two h, with standard error under 3e-3 for four θ on the edge and 1e-3 for one, and a written argument covering every step.
- **NON-ZERO:** |r| above 5 standard errors and above 1e-2, unchanged when lines move or pictures change.
- **UNDECIDED:** anything else. Only averages that the D(−1) state itself dictates are allowed.

I saved them after seeing the one-photon rows, and fixed-X values of the eight-λ rows at X=2. I didn't set a limit for the two-top row in advance, so I hold it to the 3e-3 one.

## A. Structure

**Set-up.** Use the doubled torus, with Re u in (0,1) across and Im u round the circle of length T. Photons sit at Re u=0. Every θ and λ is a closed line, integrated once round, at its own Re u. Half the lines carry a changer on the line itself (picture +½), half don't (−½).

**1. The average is not a choice.** The D(−1) state is exp(θQ+λQ′)|D⟩. Each broken charge is twice its left-moving half on |D⟩, and the right-moving half comes back on the other side. So adding a charge to lines A gives ½(QA±AQ): half leftmost, half rightmost. CYLINDER chose this "both sides" average by eye.

**2. Where spurious poles are.** They lie only at Σpᵢ·Re uᵢ=0 mod 1 (Ramond at the photon) or ½ mod 1 (NS), with pᵢ the line's picture. Alternating pictures keep the sum strictly between 0 and ±½. Every cut can then be read as picture −1, −½ or −3/2. The good assignments are one binary choice per Ramond cut.

**3. Every way the two amplitudes can differ.**

| Term | Result | Label |
|---|---|---|
| (i) θ crossing 0 to 8 λ | Never needed. Leftmost minus rightmost crosses only the photons, once round the loop | PROVED (step 4) |
| (ii) Flipping the changer between two lines | −dL, a total derivative in X and photon position. L has X(a)−X(b) replaced by ξ(a)−ξ(b) | PROVED by BRST, if both assignments are off the poles |
| (ii) Spurious poles, xi jumps | Never crossed. Any two good assignments are joined by flipping one Ramond cut at a time | PROVED (item 2) |
| (iii) Permutation walls, n θ and m changers | None. Each changer goes round with its own line and returns to itself | PROVED |
| (iv) Lines colliding | They sit at different Re u. Swapping neighbours gives an exact commutator | PROVED |
| (iv) X→0 | L~X³ or faster (item 5) | ARGUED |
| (iv) X→∞ | \|L\|<C·X^m·e^((c−h)X), so zero for h>c. Smaller h needs continuation | PROVED for h>c, CONDITIONAL below |
| (iv) Photons colliding | \|y\|^(2S−n), zero by continuation in S | PROVED by continuation |
| θ landing on the bottom photon | Zero with one bare θ on it, by LOCAL-IDENTITY at picture −½ | PROVED there |
| θ shared between two tops | Only four each survives: five or more on one gives zero | PROVED there |

**4. The steps.** Strip the outermost θ. Its leftmost and rightmost lines differ by a loop round the photons, because θ is antiperiodic once the spin structures are summed. That leaves ½[V,Q}, with the other lines untouched. Repeat four times. LOCAL-IDENTITY turns [[[[V_top,Q],Q],Q],Q] into the bottom photon at picture 0 or −1. Fixed θ components can leave a·k, a total derivative in the photon position. So

    A_top(h) − R·A_bottom(h) = ends of L = 0.

Nothing here counts the λ. The same steps cover zero-mode rows with any number of λ above zero, both photons top, and each factor in a product of cylinders.

**5. The short end.** The cuts are at good pictures, and summing the open spin structures is the GSO projection, so no closed-string weight is negative. With closed-tube length ℓ~1/X, six transverse momenta give ℓ⁻³, hence L~X³. The computed massless excesses are exactly d/dX[X³e^(−hX)] with four λ and d/dX[X⁴e^(−hX)] with six. This replaces the false e^(−const·h/T).

**Gaps, by weight.**

1. **Small h.** S₁ is a slope at h→0. With e^(−hX) taken out, my four-θ excess still grows like e^(2.2X) between X=6 and 7.6. If that is a true exponential, this top integral diverges below h≈2. Below that, equality is by continuation in h. It holds for the real amplitude only if some other changer placement converges for every h>0 and joins on to this one.
2. **String field theory cells.** I haven't matched them. Only the whole X integral is equal. If the long strip is cut at finite X and given to light fields, each side gets L at the cut.
3. **No referee.** §1 of LOCAL-IDENTITY has been refereed once. The argument above has not. The X→0 bound also assumes that the two-photon disc is regular at zero closed momentum.

## B. Numbers

h=χ², S=α′k₁·k₂. Lines are integrated on shifted lattices.

### One photon, and fixed X

| Row | Result |
|---|---|
| Six λ, bottom: two picture placements, three sets of positions, X=3 | agree to 2e-11 |
| Four θ on the edge, four or six λ, X≤1.4 | the excess is the total derivative above, to 1e-4 |
| Two photons, eight λ, one θ on the edge, X=1.6 | r=1e-8 and 6e-5 (two λ orders) |
| Two tops, eight λ, one θ of each on the edge, X=1.5 | r=1.3e-4 in one placement. With all pictures flipped the density ratio is ±0.06 |
| Four θ on the edge, eight λ, X=1.5 | r=5e-4 in one λ order. Single nestings are off by up to 15 |

**Why six-λ placements disagreed.** They didn't fix the radial order of the λ lines. Two λ have a real commutator ∝χ, and another order changes the density by 54% at X=3. Letting a spurious pole be crossed is worse, a factor of 2,500. Neither is a coarse lattice.

**A check from outside.** D347's pole formula uses no changers. It says the averaged six-λ bottom cylinder is a constant times h·∫dX X²·Σ N g_N e^(−4π²N/X)·e^(−hX), with g_N the b⁴ coefficients of the flux kernel [θ₁/θ₂]². Mine fits with one constant to 3e-4, over h=2 and 3 and two picture placements. The density at fixed X differs from it by up to 40%.

### Two photons, eight λ, integrated over everything

I changed S, h and the X grid **twice after seeing noisy results**, and the two-top row had an earlier exploratory run. Here is every set. Errors are standard errors of complex means over seeds, and include the X grid. They treat the imaginary part, which should be zero, as noise.

| Set | Row | S; h; X grid; seeds | r at lower h | r at higher h |
|---|---|---|---|---|
| 0 | two tops, three placements | 2; 3, 4; 12 fixed nodes; 1 each | 0.001−0.070i, 0.021+0.165i, −0.004+0.096i, no error | 0.002−0.018i, 0.018+0.050i, 0.004+0.029i, no error |
| 1 | two tops | 2; 3, 4.5; 8 shifted nodes; 4 | −0.020−0.033i ± 0.069 | −0.002−0.034i ± 0.030 |
| 1 | four θ | same; 2 | −0.024−0.033i ± 0.060 | 0.010−0.019i ± 0.017 |
| 2 | two tops | 4; 3, 4.5; 8 nodes; 4 | −0.006−0.027i ± 0.102 | −0.016−0.035i ± 0.035 |
| 3 | two tops | 3; 5, 7; 10 nodes; 6 | −0.006−0.005i ± 0.025 | −0.003−0.009i ± 0.014 |
| 3 | **four θ** | same; 8 | **0.002−0.005i ± 0.017** | **0.006−0.002i ± 0.008** |
| only one | one θ | 3; 3, 4.5; 8 nodes; 3 | −0.0039−0.0019i ± 0.0024 | −0.0008−0.0008i ± 0.0007 |

- **Set 0** was a quick look with N=4001. **Set 1** was stopped because the noise came from X>5, where photons nearly collide at S=2. **Set 2** was stopped because raising S moved the integral out to larger X and the error got worse. Four θ had no finished seed in it.
- **Set 3** was frozen before its results were complete. Every listed seed was run: six for two tops, eight for four θ.
- The reasons were the size of the error, not the size of r. Every mean with an error is within 2 standard errors of zero.
- **One θ needs watching.** At h=3 its real part alone is −0.0039 with a seed scatter of 0.0009, from three seeds. I looked at fixed X afterwards, with N up to 64007. At X=4.5, h=3 the density ratio is off by −1.00e-3 ± 0.06e-3, so this row isn't equal at fixed X. At X=5.2 the excess goes from −0.0042 to +0.0018 as h goes from 1 to 4.5 (errors 0.001). A change of sign like that is what P′−hP would give. I haven't shown that it integrates to zero at the 1e-3 level.
- **No row meets the criteria at both h.** Four θ misses 3e-3 by a wide margin. One θ meets 1e-3 at h=4.5 only.
- **h=5 and 7 are far from small h.** These numbers say nothing directly about the slope at h→0, which is what S₁ is.
- What they do show: in set 3 the four-θ density ratio falls from 0.8 to 0.3 near X=2.7, then climbs past 10 by X=6. The integral still comes back to 1 within 2% at h=5 and 1% at h=7.

## C. What can be said about ΔS₁

- S₁ is the **relative slope in h**, and D347 gives S₁=0 for bottom photons. So "|ΔS₁|<1e-4|S₁|" in CYLINDER has no meaning. A bound has to be on r(h) and its slope.
- From the argument: ΔS₁=0, CONDITIONAL on gaps 1 to 3.
- From the numbers: **no useful bound on ΔS₁**. They give |r| below about 0.04 and 0.02 (two standard errors) at h=5 and 7 for four θ. I won't extrapolate that to a slope.
- I=−(7/2)ΔS₁=0 then needs a_H+ε₂=0 as well (FULL-NECK, CONDITIONAL).

## Other corrections to CYLINDER

- **Item 1, the swap wall.** It is right for that chain, but it isn't a property of the amplitude. Changers that ride on their lines never meet it.
- **Item 5, eight nested θ.** The average there is right. §A item 1 now derives it.
- **Item 6, six λ.** "Too coarse to test anything" is the wrong diagnosis, as above.

## What went wrong here first

- **Too few orders.** I averaged four λ orders as if only two pairs failed to commute. A massless piece of 4.8e4 was left where D347 requires zero. The rule in §A item 1 removes it.
- **A missing term.** With two tops, r came out as −1. My raised D3 gaugino lacked its k·ψ term. With it, the density ratio is 1.0000 for X<2 in two of three placements, and the third differs as above.
- **A bad lattice.** One generator (N=32003) gave wrong, seed-dependent six-λ values for one order. N=16001 and 64007 agree with each other.

## What this rules out

- A commutator with the λ, or a changer swapping places, as a source of ΔS₁ on the separated cylinder (given §A).
- Equality at fixed X as a test. It fails for most placements of four θ.

**Strongest objection.** S₁ lives at small h, and that is where this placement stops converging. The step from h>c down to h→0 is analytic continuation. The physics there is the light-string region, which is exactly where top and bottom could be cut differently.

**Best next calculation.** Find one changer placement that converges for every h>0, and evaluate L at a finite X cut for top and bottom. Compare it with the change in the disc necks of FULL-NECK with the same stubs.

## Leaves open

- Which placement of changers keeps every open-channel cut at a good picture with four θ and eight λ?
- Does a finite cut of the long strip treat top and bottom alike?
- Would a referee accept the X→0 bound with two photons?
