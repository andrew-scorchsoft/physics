# D390: does every marked coupling carry the same a_w?

> **Reviewed 1 January 2027: WEAKENED, not broken.** [REVIEW-SAME-SCALE](REVIEW-SAME-SCALE.md) confirms the wall-change theorem for one mark and the zero deficits, with a full two-dimensional integral for the fermion discs. Three limits apply.
> - **The list of couplings below is incomplete.** The disc {wave, μ̄, w, θ} is finite as q→0 and gives a map λ→λ+mθ. Its one-mark share of E_avg is zero. Two marks are not tested.
> - **χ²w†w** also carries a shift of position whose Jacobian must come from the pure D(-1) measure. That wasn't tested here.
> - **Closure at corners** is proved only for discs needing at most three picture changers, so not for w⁴, χ²w†w, W³μλ, W⁴F or W⁶.

1 January 2027. Claude Opus 5.6, task "samescale". Script: `check_same_scale.py` (17 s). No specialist and no second agent has checked this.
Takes up gap 1 of [BLIND-MU](../d392/BLIND-MU.md). Sources opened: Agmon thesis (2.82)–(2.91); SWY 2602.21281v1 (2.14)–(2.27).

## Decision criteria (written before any number was computed)

- **Part I, wall change.** Going from a flat wall to the thesis wall, each marked disc must change by the sum over its retained legs of a_leg, with a_w=W/4 and a_μ=0. *Match*: agreement to 1% of a_w after removing the known 1/l and 1/α corrections. *Mismatch*: a difference above 1% that survives a second method.
- **Part II, flat section.** Deficit = (string, real soft wave) minus (static y-derivative). *Zero*: below 10⁻³ of the unmarked disc at q→0. *Non-zero*: larger, and stable under a change of reference vector and picture-changer position.
- A mismatch here is a relative O(1) change of a coupling, so it is worth O(Q₁y) in E_avg, not O(Q₁√y).

## Verdict

**Part I: yes.** No coupling fails. Each marked disc changes by the sum of its legs' own numbers:

| Leg | Change per leg | In |
|---|---|---|
| w, w† | a_w = W/4 | photon, w⁴, χ²w†w, Yukawa |
| μ, μ̄ | 0 (horizontal a_w, wall −a_w) | Yukawa, χμ̄μ |
| λ (the D(-1) modulus θ_α̇) | 0, in the same way | Yukawa |
| χ | a_χ = −(ω/π)(2l−π) | χ²w†w, χμ̄μ |

**So "a_w per w leg" is right, but incomplete.** With thesis walls on D(-1) strips too, every χ leg carries a_χ. It cancels against d⁶χ.

**Part II: zero deficit** on the photon disc and on both fermion discs (NUMERICAL). The w⁴ disc is W4-WAVE's job.

So W cancels from the integrated amplitude at this order, and nothing is added to E_avg. CONDITIONAL on §1's hypotheses, and for w⁴ in the flat section on W4-WAVE. c_half is still not decided.

## 1. General argument

Cut a strip i between the blob {C,A,i} that holds the wave C and the unmarked rest {i\*,B}. Let s be its length, with the join at s=S(m), where m is C's position in its blob.

**Hypotheses**

- **H1, closure.** With vertical segments and ξ¹ exchange included, the marked form is closed.
- **H2, factorisation.** Past the join, in the picture assignment of the two vertices, the retained part is ρⁱ(m)e^(−hs)V_(iB)ds. The same off-shell vertex {C,A,i} is used in every diagram, and V_(iB) is the unmarked coupling.
- **H3, order.** h>0 first, then h→0, then q→0. Walls are flat where C is near a brane edge.
- **H4.** One mark, so a strip that does not touch C's blob has a fixed wall.

**Theorem.** Change S to S+δS, and let Xⁱ=−∫δS(m)ρⁱ(m)e^(−hS)dm to first order in δS. Then

    marked action → marked action + Xⁱ∂ᵢS,      annulus exponent → annulus exponent + ∂ᵢXⁱ (graded).        (1)

*Proof.* The full form is integrated on both sides of the join, so by H1 moving the join changes nothing in it. The only dependence on S is through the retained part that is taken out beyond the join. Its lower limit moves, which gives −∫δS ρⁱV_(iB).

- If the strip separates, V_(iB) is the coupling of the other blob, whatever it is. Sum over strips to get Xⁱ∂ᵢS. Other strips of the same diagram are subtracted independently, so they only complete the two factors.
- If it does not separate, the retained part is the same blob closed on itself, which gives ∂ᵢXⁱ. ∎

**PROVED given H1–H4.** Hence ∫(−X·∂S+div X)e^(−S)=0 row by row, and unequal numbers for w and w† do no harm either. For one leg A=i and Xⁱ=a_i φⁱ.

This extends equation (3) of [RHO-PARTNERS](RHO-PARTNERS.md): no zero-momentum mark and no flat collar are needed. It says nothing about the flat-section value itself. That is Part II.

**Why μ gets nothing.** On a Ramond strip H2 puts one changer on the strip. The retained part is then X₀b₀/L₀ on the ground state, which is of order χ. So ρ=0 at χ=0, for any wall. The same argument removes the corner with two Ramond strips (two moved changers), which I did not integrate. At order h it leaves a small map for μ, paired with its Jacobian as in [MU-SEAM](MU-SEAM.md) (4).

## 2. a_w from scratch

A mode sum for 4∂X∂̄X on the strip, with δG=−ω(η−qℓ−ℓq), gives

    j(u) = ω[(4+2x)+(4−2x)cos u]/(8π sin²u),   finite part of ∫j = 0,
    a_w = −∫ j ln(l sin u) du = −(ω/8π)[8l+4xl′−(4+2x)π] = W/4.                                       (2)

The size and sign are fixed by the classical energy h. The mass becomes h(1−ω+2a_w). This agrees with BLIND-MU, sign included.

## 3. Part I, direct tests (NUMERICAL)

**Photon disc.** I sewed the thesis disc (2.86) exactly to a disc {w,w†,photon}. The join is S=2lnα+ln(l sin u), for any hard coordinate. I then integrated the full photon integrand of [SOFT-PHOTON-DISK](SOFT-PHOTON-DISK.md) between the flat and the sewn join:

| x | l, α | w† end / a_w | w end / a_w |
|---|---|---|---|
| 0 | 6, 100 | 1.00003 | 1.00003 |
| ½ | 6, 100 | 0.99992 | 0.99992 |
| 2 | 25, 1000 | 1.00001 | 1.00001 |

So the total is 2a_w. The small differences are massive levels, which the strip beyond the join returns.

**SOFT-PHOTON's finite-part rule** drops ln(1/ρ₀) at fixed |z|. That is a flat wall, so its "no remainder" does mean a_w=0 in that scheme. The two statements agree.

**Fermion discs.** I wrote a separate engine with spin fields for {C,μ̄,w,λ} and {C,μ̄,μ,χ}.

- Descent, N(both changers on C)−N(one at p)=∂F, holds to 10⁻⁶ at generic momentum and polarisation.
- At all four Ramond legs the horizontal piece is +1.00000 and the vertical one −1.00000, in units of a_w (or of a_χ for λ). The changer-at-p residue vanishes like e^(−S).
- At the two NS legs the changers do not move, and the shift is a_w (w) and a_χ (χ).

**χ²w†w.** In a fixed separation the two-leg disc gives 2a_w. With χ as string legs, (1) gives 2a_w+2a_χ. I did not integrate the five-point disc.

## 4. Part II, flat section, real wave

| Disc | Static value | String minus static |
|---|---|---|
| photon, x=0 and x=2 | 0 for D | 6×10⁻⁵, 4×10⁻⁵ after extrapolation; linear in q |
| {μ̄,w,λ} | 0 | O(q²) |
| {μ̄,μ,χ}, χ normalised as a string leg | 0 | O(q²) |

- On the fermion discs the q=0 density is the bare strip density, whose finite part is zero. The rest is O(q²).
- Only the 1/q∥² pole at the D3 edge could undo that. Its coefficient is zero (below 10⁻⁶), for D at two reference vectors and for a general wave. For D the operator emitted there is ψⁿψᵐ, one direction along the brane and one across it, which these legs cannot absorb.
- Walls along both brane edges have a non-zero one-handed constant and a zero two-handed mean.

I did not run a separate two-dimensional quadrature for the fermion discs.

## 5. Where it does fail

Each of these would give a false mismatch:

1. **No Ramond wall.** Every μ or λ leg would then carry a wrong a_w or a_χ.
2. **A changer on an external NS leg next to C.** Then H2's picture assignment is wrong. For a raised χ along direction i the curved wall gives an extra −¼e′_ii, with no l in it. The flat wall hides it, because ∫cos2α=0. Its vertical segment is +¼e′_ii (checked). For a raised w† I find by hand an extra ∝cos u, which integrates to zero on the symmetric wall but not if l≠l′. Anyone doing W⁴ with raised w† and a curved wall should include this.
3. **Different {C,w,w†} vertices in different discs.**
4. **One-handed edge walls.**
5. **Modes with no action.** Equation (1) helps only if X·∂S exists. The D(-1)/D(-1) annulus shifts by 8a_χ=(6+4−2)a_χ. The 6 cancels against χ. The 4 (x_∥) and −2 (ghosts) need the maps to physical position and gauge volume, which are in [COLLECTIVE-MAPS](COLLECTIVE-MAPS.md) and the thesis closure, not here. They multiply every row alike.

ξ¹ is not a failing leg. It has no strip length, so it never contributes a ρ; it sits inside H1. Its edge wall is the only place where its regulator matters, and there the two-handed mean is zero.

## What this rules out

W, or any constant made by choosing a curved collar, as a source of c_half at one mark. It also rules out reading BLIND-MU's constant (4+2x)π as physical.

**Strongest objection.** H1 is assumed for the complete string-field vertex set. I tested it disc by disc, not at corners where a brane edge and a Ramond strip meet with changers at different places. There the wall is flat, so I expect only dropped powers, but I have not integrated it. Also, Part I is close to a Stokes identity. The part with physical content is Part II, and there the hard case is w⁴.

**Not done.** Photon discs dressed with θ or with μ̄, w, λ; two marks; the axion.

**Best next calculation.** W⁴F or W⁶ with one real wave in the flat section, including the ξ¹ seam. By (1) a flat wall loses nothing.

**Leaves open.** Is there a flat-section deficit at relative order √g_B? Equation (1) cannot see one.
