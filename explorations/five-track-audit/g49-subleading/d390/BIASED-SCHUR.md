# D390: the biased W+ pair test with the actual string discs

> **Update, 1 January 2027.** [FULL-NECK](FULL-NECK.md) derives the segment asked for below. It supplies exactly +2/p+2 for the two shifted μ, so the unexplained −2 is a placement effect and nothing is left over (NUMERICAL). Ignore the remark below about the referee's factor ½; that factor was a mistake.

1 January 2027. Claude Opus 5.6, task "schur". No specialist and no second agent has checked this. Script: `check_biased_schur.py` (80 s; `--full` about 4 minutes).
Opened: D396 OPEN-GROUND, OPEN-REVIEW and LONG-OPEN-BOUND §§1–3, D394 PROMOTION, SWY 2602.21281v1 §§2–3, MAP-CALIBRATION, SOFT-PHOTON-DISK. Later D397 BIASED-DISK, BOTTOM-PAIR, TOP-DISK, TOP-REVIEW. Last, [THETA-DRESS](THETA-DRESS.md) and the top of its [review](REVIEW-THETA-DRESS.md).

**How blind this is.** The bottom pair, the two-θ on-shell values and rough off-shell values came first. I then opened the D397 notes, two of which state THETA-DRESS's conclusion in a sentence. The eight-θ on-shell numbers and the off-shell W values came after that, but before I opened THETA-DRESS itself. They are independent in method, not blind to the answer. **Three things came after I had read THETA-DRESS and the top of its review:** the contours kept beside their own photon (the review's idea, run on my engine with flux), the massless-μ runs, and the −2/p−2 limit in §4.

## Criteria, written before any top number

Notation: ν=J₀ (exact angle/π). W± has weight h∓ν. p=2α′k₁·k₂ in the open metric. D is the disc over its one-photon factors, so it starts as 1/(2h) on the line ν=h.

- ZERO: |D_tt−D_bb|<1e-3 as h→0, three h values, two changer placements, no trend in p.
- NON-ZERO: above 1e-2, stable under placement and quadrature. UNDECIDED: otherwise, or if the calibration fails.
- CLASS: along ν=rh, h times the change in the light part of the pair loop must go to 0 for every r.

*Two changes since.* I first wrote the class test for W externals only; it needs the Ramond externals too (§4). The eight-θ integral was done in one fully numerical placement; the second has its contours beside their photon (§3).

## Verdict

**The biased test gives zero: D_tt=D_bb to 4e-7 or better for h from 0.05 to 0.2, so a_H+ε₂=0 in D396's class.** At h=0.3 I get 3e-5, limited by the tail fit. NUMERICAL for the discs.

**But the class D396 assumed is not automatic.** With changers on the θ, the W-only coefficient picks up −(2/p)(1−J₀/h). That vanishes exactly at the biased point, so the biased W test alone cannot see it. The reading for J₀=0 is CONDITIONAL on §4.

This is not c_half=0.

## 1. The disc

Put W+ at 0, W̄+ at ∞ and the photons at 1 and x; the D3 is z>0. The dotted flux shifts the twist of both planes the same way, and W± are e^(−φ)e^(is(H₁+H₂)) with s=ν∓½. The twisted Green function is g_a(x)=Σx^(n+a)/(n+a), with a=½+ν for x<1 and ½−ν for the other order.

Transverse null triplets make one dotted spinor "up" and the other "down". Then k₁ sees only Z̄ and k₂ only Z. The exact on-shell result is

    D_bb = ∫₀¹ e^(−p g_(½+ν)) x^(2ν−1)/(1−x) dx − ∫₀¹ e^(−p g_(½−ν)) x^(−2ν)/(1−x) dx.      (1)

| Calibration | Result |
|---|---|
| W− pole | 1/(2h), residue 1; no W+ pole, which charge forbids |
| J₀=0 | g=ln[(1+√x)/(1−√x)], the known half-twist function |
| p→0 | D_bb = π/sin(2πh) = 1/(2h)+0+O(h) |
| h→0 at fixed p | finite part 2[ψ(½)−ψ((1+p)/2)], zero at p=0 |
| One-photon factors | 1 for the bottom, k³ for a top with four explicit θ; no dependence on h or ν, on or off shell |

D397's constant-field value also has finite constant zero. It differs from (1) at O(h), as expected: that is a different probe.

**The lower-degree piece.** The D3 photon pole has residue +1/p from one ordering and −1/p from the other. They leave π tan(πν), of order h. So its partner at the target degree vanishes as h→0.

## 2. How the θ currents act

The flux is purely dotted, so the D3 still preserves the undotted charge with no rotation. At each W the current goes as z^(−1/2), for both W±, with or without a raised changer. The ends of the edge integral therefore give nothing.

Two raised currents meeting on the edge have a double pole. I define the integral by displaced contours, and both nestings agree. I also integrated along the edge direction itself, without closing the contour (two θ); it matches to 1e-6.

**Ghost terms.** I keep e^φG only. A raised current's extra pieces are ∂(cξj) and a bη term. In pairs they leave a total derivative in an integrated position. It drops on shell with these contours and with c fixed at 0, 1, ∞. No changer sits on a W. ARGUED here; the THETA-DRESS review tests it with ghosts.

## 3. On-shell results (ν=h)

| | h=0.2, p=3 | h=0.1, p=3 | h=0.1, p=2 |
|---|---|---|---|
| Bottom, (1) | 0.9494776 | 2.5838382 | 2.9296075 |
| Two θ, changers on gaugini | 0.9494777 | 2.5838382 | |
| Two θ, changers on both θ | 0.9494777 | 2.5838382 | |
| **Eight θ** | 0.9494778 | 2.5838383 | 2.9296076 |

- Eight θ also agrees at h=0.05, to 4e-7 at p=2 and p=3. I took h=0.3 out of the quick script after it missed a 2e-5 tolerance (4e-5 with two θ): excited states at gap ½−h die off slowly there. A longer two-θ run gave 1e-8.
- **What was explicit.** Four θ, two of them raised, acting on a top photon. The other four have their changers on photon 2, so I pulled them exactly and put in the bottom vertex. That step is the Ward identity, not a test of it.
- **Stronger.** Keep the four θ contours beside their own photon. Then the integrands agree at every x, to 3e-7, for W+, W− and all four μ outside, on and off shell. In that chart ΔA′ and ΔB are zero separately, at every J₀/h.
- **Massless μ outside (h=0), changers on θ: zero in the cases I could resolve, not all.** At ν=0.15 and 0.2 both kinds are below 1e-3 where run, and the unraised kind gives 1e-6 at ν=0.25. The raised kind first gave **4.000** at ν=0.25, for p=2 and 3. I then added an excited state of gap b=½−2ν, which my fit had left out. Its coefficient over b is −3.35, −3.74, −4.44, −5.13 at ν=0.2, 0.23, 0.27, 0.3, so it passes through −4 at 0.25 and cancels the 4. That repair came after seeing the number. For ν>0.25 this state grows and I have **no reliable value**: at ν=0.3 the total moves from −4.9 to −3.0 with the strip cutoff. The script asserts only the resolved cases.

## 4. The class test

Off shell I use strip lengths for the W coordinates and leave the changers on both θ.

- **W outside, two θ:** D_tt−D_bb → **−(2/p)(1−J₀/h)**. Six digits at r=0 and ½, p=2, 3, 4, with no p⁰ partner. The one-photon factors stay at 1, so A′ does not compensate.
- **Source:** the light Ramond state μ, when both changers end up beside one photon.
- **Eight θ** has the same W shift at J₀=0. It is the −2/(2s) wall of THETA-DRESS after its referee's factor ½, since p=2s. So that wall is absent for the physical biased W+.
- **Two θ, whole light loop:** count μ outside with weight ½. At r=0 the shifts cancel to 1e-7 at each h. At r=½, h·ΔC is −0.020 at h=0.1 and −0.0033 at 0.05, heading to 0.
- **Bottom pair:** at p=3 the biased value, and the loop at r=0, ½ and 0.9, all tend to −4.7726=2[ψ(½)−ψ(2)]. So the reduction in D396 works on a case with a non-zero answer, with no κr² term.

**Eight θ, whole light loop, same placement: not closed.** The two μ whose currents are raised shift by −2/p. The other two shift by −2/p−2, and that −2 does *not* fall with p. A naive sum would leave h·ΔC=+2 at J₀=0. I read it as a mismatched placement, because it vanishes for a massless μ (where resolved, §3) and is absent in the chart of §3. I have not derived the segment that removes it.

**Why I still read zero.** The light loop can only have poles at h=±J₀ and h=0. All three residues are physical discs, and the eight-θ differences vanish there for the small ν that matter. If the numerator is jointly analytic in h and J₀, it is then divisible, and nothing is left at 1/h when J₀=0. CONDITIONAL on that analyticity.

## What this rules out

- A non-zero D396 biased Hessian: D_tt−D_bb is below 1e-6 for h from 0.05 to 0.2.
- A κ(J₀/h)² contact in the bottom pair.
- Using the W external alone at J₀=0 when changers sit on θ.

**Photon collision and h→0.** The on-shell identity holds at each fixed h, so no limits are swapped. At x→1 the integrals converge for p>1 and I continue in p. With contours beside their own photon the integrands agree right up to x=0.9, so any collision face is the same for top and bottom in that chart. I did not build D397's common neck, so that is not settled.

**Strongest objection.** The p⁰ term −2 for two of the μ is at the target degree. I have only an argument that a proper section removes it.

**Best next calculation.** The vertical segment carrying the two θ changers from the wrong photon back to their own, with a massive μ outside, eight θ and ghosts. It must supply +2.

## Leaves open

- Does one string-field section make the full W and μ kernel analytic in h and J₀ with eight θ?
- The saturated row ΔS₁ in D396's formula is not touched here.
- Nothing here is observable in an experiment.
