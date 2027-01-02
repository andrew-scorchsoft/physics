# The flat measure of one D(-1): does the annulus with two φ supply it?

> **Half repeated blind, 1 January 2027: agrees.** [BLIND-GAUGE](BLIND-GAUGE.md) ([part 1, saved first](BLIND-GAUGE-PART1.md)) derived g and z without seeing this page, and gets the same values in both sections to 10⁻⁵. The late fixes and the weight −g+z/2 are right (its weights were only partly blind). It also computes the κ shift on both discs: log 2−3/2, the same on each. [BLIND-ANNULUS](BLIND-ANNULUS.md) has since repeated the annulus W, and agrees: −0.424703 and −1.350585, which also closes the 5×10⁻⁵ left over below. That repeat was only partly blind: it saw equation (1) without values. W and l=0 both depend on where the two-fermion blob's changer sits, and [D400 MEASURE-WARD](../d400/MEASURE-WARD.md) has since derived that they move together: Δl=173/48−ln(2)/2 and ΔW=−173/3+8ln(2), so ΔW=−16Δl. [RAMOND-LEG-MAP](RAMOND-LEG-MAP.md) reproduces this from the full cyclic vertex, corners and combinatorial factor included, though not blind. [UNEQUAL-WEIGHTS](UNEQUAL-WEIGHTS.md) finds the identity holds with unequal χχ weights too, once a legal cyclic vertex is used. So §6 below is no longer undecided for one D(-1). Nobody has repeated that calculation.

1 January 2027. Claude Opus 5.6, task "pured1". Script: `check_pure_d1_measure.py` (80 s), own code. No specialist and no second agent has checked this.
One D(-1) in flat space, no D3. Takes up the number left open in [BI-LAMBDA](BI-LAMBDA.md) §5. Section rules from [BI-TEST](BI-TEST.md).

## Verdict

**Δ=0. The D(-1)'s one-loop φ² term is exactly the Jacobian of its own map, once the auxiliary field ξ¹ and the gauge volume are counted.**

    W = 12κ − 16l − g + z/2                                                        (1)

- W: annulus with two φ, retained massless strips removed. κ, l: maps φ→x, ψ→θ. g: field-theory gauge parameter → rigid U(1) angle. z: φ² slope of the ξ¹ kinetic term.
- **PROVED as algebra** for every blob shape, leg centre and cyclic, reflection-symmetric changer weight, **given** the free-field forms of §3 and long stubs. NUMERICAL to 5×10⁻⁵ in two sections.
- So the D(-1) supplies 8κ−8l for the six transverse φ and eight λ, and 4κ−8l for the four x and eight θ. **C doesn't move.** That doesn't decide c_half.
- **Warning: the annulus alone is not the Jacobian.** It misses by −g+z/2, which is about −4 here. My own prediction in §1 left out z.

## 1. Prediction and criteria

Saved before any calculation, and before opening anything in the repo except the brief. Left as written.

Map from string field theory modes to true coordinates, in a given section:
x^M = phi^M (1 + kappa phi^2), theta = psi (1 + l phi^2) (+ phi^M phi^N Gamma_MN psi, zero by symmetry, traceless anyway).

Bosons: d x^M/d phi^N = delta(1 + kappa phi^2) + 2 kappa phi^M phi^N, so det = 1 + (10 + 2) kappa phi^2.
Fermions: d^16 theta = (1 + l phi^2)^(-16) d^16 psi. So

    d^10x d^16theta = d^10phi d^16psi [1 + (12 kappa - 16 l) phi^2 + O(phi^4)].

Split for phi in the six transverse directions: transverse phi 6+2 = 8 kappa; four x: 4 kappa; eight lambda: -8 l; eight theta: -8 l.
The same annulus function multiplies every block, so it cannot be split by itself. The split only means something with sources: external
phases exp(ik.x) and the theta^8 wavefunctions, written in phi and psi, carry their own factors, and integrating over the four x and eight
psi-theta gives back -4 kappa + 8 l. So a calculation which uses undressed external legs for x, theta must keep only 8 kappa - 8 l; one
which dresses them must keep 12 kappa - 16 l. Either is consistent. Mixing them is an error of 4 kappa - 8 l.

If the rigid U(1) parameter is a_rigid = a_SFT (1 + g phi^2), dividing by the field theory gauge volume gives a further factor. With
Z = int dphi dpsi exp(W phi^2)/int da_SFT and the true weight int dx dtheta/int da_rigid, the statement to test is

    W = 12 kappa - 16 l - g,  W = (one-loop annulus with two phi, retained massless strips removed) at order phi^2.

Criteria. Delta := W - (12 kappa - 16 l - g).
- ZERO: |Delta| < 1e-3 max(|kappa|,|l|,1/10) in two sections with different (kappa, l), W from correlators and not from translation invariance.
- NON-ZERO: |Delta| > 10 x numerical error, same in two sections or explained by an identified missing section term, and survives a search for
  missing regions (walls, ghosts, xi^1, collisions).
- UNDECIDED: any contribution to W was fixed by translation invariance, or Delta depends on the section.

*What happened to the criteria.* The formula in §1 has no z. Read literally it fails by −4.59 and −4.33 in the two sections. The missing term is the integral over ξ¹, a mode the task told me to include. I computed it from its own disc (§3). With it, both sections pass. I found it by asking why the ghost loop has two states and the gauge volume only one, after seeing the mismatch. So this isn't a blind success.

## 2. The section

- Long strips of length 2a for cubics. The four-φ vertex has legs at 0, t, 1, ∞. Leg 4 has size e^a q(t) and centre c(t); the other legs follow by rotation. Near collisions q=1−t/2, as sewing demands.
- Changers: weights p_ij(t) for "legs i, j in picture 0". A φφ collision puts one on either φ with weight ½, so ξ¹ is not sourced. **Loops sew legs of the same vertex, so it must be symmetric in all four legs.** That forces weights on retained legs too: (13),(14),(23),(24) for t<½ and the rotated set for t>½.
- φφψψ vertex: its one changer sits on either φ with weight ½. Exchanging the two ψ's forces that. Long Ramond strips carry X₀.

## 3. The pieces, all from correlators

**κ.** Three φ's near a point on the disc, probed far away: wall round the blob minus the pair-regulated integral inside. For ½,½ weights

    κ = ln 2 − ½ + ∫₀^½[1+(1−t)⁻²] ln q + ∫_½^1[1+t⁻²] ln q − 3 ln q(½).

This is D397's K(ρ) with constant ln 2−½ instead of 1. With BI-TEST's weights, which never use the retained leg, my code returns their 1.1207. Those weights aren't cyclic, and averaging them over rotations gives mine. The shift, −0.807, should be common to all discs (ARGUED).

**l=0**, for any blob. ψψφφ symmetric in spinor space is δ, so θ and λ share one l. φᴹφᴺΓ_MNψ vanishes for one D(-1) because φᴹφᴺ is symmetric. BI-LAMBDA's l=−2ln[(1+r)/(1−r)] agrees at r=0. Its r≠0 isn't symmetric under exchange of the two fermion legs, so it can't be the vertex used in the loop.

**g.** The same blob with c∂ξe^(−2φ) as third leg.

**z.** Disc with ξ¹=c∂c∂ξe^(−2φ) twice and two φ's. With both changers on the φ's its integrand is coth(x/2) d(strip length). Moving a changer gives no wall on this disc. Its other integrands differ because ξ¹ isn't closed: Qξ¹=2cη up to sign. That 2 also normalises z.

**W.**

- φφ on one edge: ⟨JJ⟩=1/(2sinh²(x/2)). One on each edge: 1/(2cosh²(x/2)), opposite sign, counted once for x on the whole line. Bulk spin sum zero at each point for both.
- Removing the strips leaves walls at the edge of the removed region. On NS I took ϑ₃−ϑ₄ with the exact superghost correlator and averaged X over its contour. One changer on the strip kills the whole massless trace (10 φ less 2 ghosts), as X₀ does for R.
- The R row is a total derivative. Its ends cancel between same-edge and opposite-edge pairs: 0, equal to −16l.
- When both changers are on the strip there is also a wall along x. Dropping its sign rule changes W by 32.6.
- Odd spin structure: ten ψ zero modes, too few insertions, so 0.

**Cross-checks that could have failed**

| Check | Result |
|---|---|
| φ walls by two routes | equal, no constant left |
| Two-changer NS wall by two routes, and against the one-changer walls | equal |
| Gauge-parameter walls against the separate ξ¹ disc, five configurations | equal |
| c(t), c′(t) in (1) | cancel, though W, g and z each depend on c |
| ln q terms in (1) | a total derivative |

## 4. The sum

| | I: q=√(1−t+t²) | II: reshaped q, moved centre |
|---|---|---|
| κ, l | 0.31380, 0 | 0.20117, 0 |
| g | −0.40167 | −0.56263 |
| z/2 | −4.59197 | −4.32720 |
| W | −0.42475 | −1.35063 |
| 12κ−16l−g+z/2 | −0.42470 | −1.35058 |
| **Δ** | **−5×10⁻⁵** | **−5×10⁻⁵** |
| Δ without ξ¹ | −4.59 | −4.33 |
| Δ without gauge volume | 0.40 | 0.56 |

The 5×10⁻⁵ is a quadrature cut. Exactly: the ln q terms give 8(t−2)(t+1)(2t−1)/[t(t−1)]·ln q, with ends −16. The rest integrates in closed form to +16.

**What went wrong first.** An orientation sign in the gauge-parameter blob, a factor 2 and a sign in the two-changer ξ¹ term, and the missing z. I fixed each by its own rule (orientation of du dv; the b–c operator product; agreement of §3's third check), but I did see Δ≠0 before each. Anyone refereeing this should start there.

## 5. Agreement with BI-LAMBDA

- (1) is the 8κ−8l it asked for plus 4κ−8l. If external phases and θ wave functions are written in φ and ψ, the second part cancels against them. If not, it must be left out of the measure. Mixing the two costs 4κ−8l.
- No gap, so C moves by 3Δ=0. CONDITIONAL on κ in the mixed discs coming from the same cyclic blob.
- [MAP-CALIBRATION](MAP-CALIBRATION.md) §4 takes the gauge volume as unchanged. In these sections g≠0: removing the gauge-parameter strip near φφ leaves a finite piece. That is harmless if g and z are counted once, with the D(-1), and wrong if the annulus alone is set equal to the Jacobian.

## 6. Unequal weights P, 1−P at collisions

The sum without ξ¹ exchange doesn't depend on P at all, and has no logarithm: the two collision ends cancel (PROVED, same terms). ξ¹ exchange itself, of order (P−½)², also needs the ξ¹ tadpole on the annulus. **Not computed, so this case is UNDECIDED.** BI-LAMBDA's (P−½)log ε sits on a mixed disc and isn't tested here.

## What this rules out

A position-dependent measure for one D(-1) from the one-loop φ² term, as a hidden source of 24(l−κ) in C, in these sections.

## Strongest objection

Once the bulk spin sum is zero, W is all walls, and both sides use the same vertex. So much of (1) is forced by sewing; what can fail is a constant, a sign or a missing mode. I did miss one. The overall sign of z comes from matching the gauge-parameter walls, not from a separate evaluation. Finite-stub terms e^(−2a) are dropped.

**Best next calculation.** A fresh agent should derive (1)'s z and g blind. Then put the cyclic blob into the μ̄μχ³ and w̄wχ³ discs and check that both κ's move by −0.807.

**Leaves open.** Does ξ¹ exchange with its annulus tadpole vanish on its own for P≠½?
