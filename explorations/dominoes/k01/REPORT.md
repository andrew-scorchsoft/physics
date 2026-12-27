# K01: one formula for graviton blur

27 December 2026. One agent, with a check script. **No referee has read this and no specialist has checked it.**

**Bottom line.** The general formula isn't ours: it was in print by 2018. Of the six questions, one is answered outright (Q0292), two under stated assumptions (Q0299 and Q0310) and two in part (Q0293 and Q0295). The sixth (Q0311) already had its equation claimed in print. The effect is far too small to measure: at most about 10⁻²⁷ in the published estimates, and usually far less. **This doesn't meet the bar.** It's a tidy-up, worth a short note at most.

## The formula (KNOWN)

Two histories of a body have stress tensors T₁ and T₂, and ΔT is the difference. Both conserve energy and momentum. The waves start in a Gaussian state with zero average. The interference shrinks by e^(−Γ), where (ħ = c = 1)

$$\Gamma=\tfrac12\,\mathrm{Var}\Big[\tfrac12\!\int\! h_{\mu\nu}\Delta T^{\mu\nu}\Big]=2\pi G\!\int\!\frac{d^3k}{(2\pi)^3\omega}\,(1+2n_k)\Big[\Delta\tilde T^*_{\mu\nu}\Delta\tilde T^{\mu\nu}-\tfrac12|\Delta\tilde T|^2\Big]+\text{(squeezing term)}.$$

n is the number of gravitons per wave. For a small slow body, with Q the trace-free mass quadrupole, this becomes

$$\Gamma=\frac{G}{10\pi\hbar c^5}\int_0^\infty\! d\omega\,\omega^5(1+2n)\,|\Delta\tilde Q_{ij}(\omega)|^2 .$$

Sources are in [PRIOR-WORK.md](PRIOR-WORK.md). It assumes weak gravity, waves that start unentangled from the body, and histories fixed in advance.

## Kill test, run first

| Problem | Does the question reduce to the formula? | Result |
| --- | --- | --- |
| Q0292 | The sign question does. The spinning particle's full motion doesn't | **Answered**: the sign change isn't physical |
| Q0299 | Yes | **Answered** for fixed histories and a flat spectrum. The growth laws were already on our leads page |
| Q0310 | Yes, if the bath is an ordinary thermal state of gravitons | **Answered** on that reading only |
| Q0295 | Only the leading term | **Partly**: full time law at every temperature for that term |
| Q0293 | Yes, but it's close to a restatement | **Partly**: gives the baseline, and can't test the principle |
| Q0311 | No. It asks for an equation, not a number for fixed histories | **Mostly known**: equation claimed in 1701.04122 |

So the domino's claim that it "settles" Q0293 is too strong, and Q0292 is stronger than expected.

## Results

### 1. Q0292: the returning coherence is a slip in the formula, not physics

The source, 2309.07236, finds a rate that changes sign with the squeezing angle and says it "warrants deeper investigation".

**PROVED (one line).** Its rate is a kernel Re[u(t)u\*(t′)] integrated over both times from 0 to τ. For each frequency that's |∫u dt|², which can't be negative. So with the source's own minus sign, coherence is lost at every angle, squeezing strength and cut-off.

**The paper disagrees with itself.** Its last appendix integrates the same thing and gets −(0.0022 + 0.00085 cos φ − 0.00084 sin φ), which never changes sign. We get 0.00228, 0.00086 and −0.00085 by direct integration (NUMERICAL). The closed form in its main text has an angle part 11 times the steady part, so it does change sign, and so does its figure.

- **It matters for the headline.** At angle π/2 and r = 1.2 the main-text formula is about 6,000 times larger than the integral it stands for. With the rest of the paper's normalisation left alone, the claimed 1% loss would need r of about 5.6, not 1.2.
- **We don't know where the slip came in.** We read arXiv v2, not the journal version. The figure doesn't match the printed closed form's signs either.
- **A second worry, not settled.** The two branches move at +v and −v, so mv² is the same in both and the leading difference should vanish in flight. Two 2026 papers say mirror-image branches don't blur at this order. The source gets a non-zero v⁴ term. The authors would need to explain this.
- **Rates can still dip below zero for a while.** Only the total is bound to be positive. That's ordinary, and the total for any state is covered by 2607.20867.

### 2. Q0299: what replaces the sharp cut

For a flat inflation-type background with averaged phases, n goes as 1/ω⁴ and (PROVED, by Parseval)

$$\Gamma=\frac{3H_0^2\Omega}{40\hbar^2}\int_0^\infty\!\omega|\Delta\tilde Q|^2d\omega=\frac{3H_0^2\Omega}{80\hbar^2}\iint\frac{|\Delta Q(t)-\Delta Q(t')|^2}{(t-t')^2}\,dt\,dt' .$$

No cut-off is needed for a closed loop. Three laws follow:

- **Same shape and size, stretched in time: no change at all.** Replacing t by t/T leaves the double integral alone. PROVED.
- **Held apart at a fixed size: grows as the logarithm of the time.** The coefficient is 2 per e-fold (NUMERICAL, 1.99993).
- **Flying apart at fixed speed and back: grows as T⁴**, because the size grows as T and Γ goes as size⁴. PROVED by scaling.

So T⁴ measures how far the branches got, not how long you waited. Even then the sharp cut overshoots: for a straight trip out and back the coefficient is **0.148**, against 1 from the cut-off formula in 2609.08584 (NUMERICAL, two methods).

A spectrum Ω ∝ ω^s gives T^(−s) at fixed shape and size. A sudden jump in ΔQ makes the integral infinite, so a start and stop must be smooth. All this needs T far shorter than the age of the universe.

### 3. Q0310: a moving bath

**PROVED, for fixed conserved histories.** Γ is the same in every frame.
1. The measure d³k/ω is invariant.
2. For a conserved source on the light cone, the TT sum equals the bracket above, which is a scalar.
3. A bath with four-velocity u has n = 1/(e^(ħk·u/T) − 1), also a scalar.

A squeezing term changes by the matching phase, so it drops out too. In the script a relativistic source and a moving bath give 0.21307301 in both frames.

**The rule:** the bath keeps its temperature and gains a direction of motion. In a body's own frame, each direction has temperature T/[γ(1 − V·k̂)].

**Does speed matter? Yes, speed relative to the bath.** For a slow body and a hot bath the rate per unit of the body's own time changes by
- 1 − (5/14)V² for a quadrupole stretched along the motion
- 1 − (1/14)V² across it
- η/sinh η averaged over directions, with V = tanh η. This matches the scalar-field result in 2611.04512.

**Limits.** 1305.5231 says no physical representation of the Lorentz group is known for these waves. Standard theory has one, in which a frame change also makes a gauge change, and conserved sources can't see that. But the authors also treat Θ as a noise level that may not be a real temperature. If gravity isn't a quantum field, this answer doesn't apply.

### 4. Q0295: blur at any temperature

For a constant difference in ΔQ̈ lasting a time t, the leading term gives

$$\Gamma=a'\Big[\ln\Lambda t+\ln\frac{\sinh(\pi t/\beta)}{\pi t/\beta}\Big]+\text{const},\qquad \frac{d\Gamma}{dt}\propto\frac{\pi}{\beta}\coth\frac{\pi t}{\beta}.$$

- **PROVED** as an integral, by the same steps as the electromagnetic twin (KNOWN there).
- **Check.** Expanded, it gives 1, ⅓, −1/45 and 2/945, the four coefficients the source prints for N₄. For hot baths it gives the source's constant rate.
- **Meaning.** Logarithm first, then t², then steady growth once t passes about ħ/kT. The logarithm comes from switching on suddenly.
- **Not covered.** The source's terms N₁ to N₃, which it treats as corrections to the free motion, and the back-reaction beyond a phase.

**A factor of 2.** The source's overall coefficient is twice ours. Ours, Γ = (GkT/5ħ²c⁵)∫ΔQ̈² dt, agrees with 2607.20867, with the logarithm in 2609.08584, and with equal energy per wave in a hot classical bath. Two published lines suggest why: its noise kernel uses the full anticommutator where half is needed. This is a hand check. The time law isn't affected.

### 5. Q0293: two different bodies

For small slow bodies, Γ₁/Γ₂ is the ratio of the ω⁵(1 + 2n)|ΔQ̃|² integrals. If the two quadrupole histories match, so does the blur, whatever the bodies are made of. PROVED within the formula.

Spin first enters at relative size (ħ/mcd)², up to a number of order one: about 10⁻¹³ for an electron and d = 1 micrometre. CONJECTURE: we estimated it and didn't work it out.

**Why it isn't a test.** The formula assumes gravity couples to everything through T, which is the equivalence principle. It says what to expect if the principle holds. It can't say whether it does.

### 6. Q0311: electrons

The operator equation is in print for bosons and is claimed for fermions. As an example of size, take an electron with branches at 0 and 1,000 km/s along one line in a 1 K graviton bath. The rate is about 1.5 × 10⁻⁴⁴ per second. That's our formula with fixed histories, not a solution of the equation.

## Checks

[check_k01.py](check_k01.py) runs in about 3 seconds with no failures. It compares with 8/15 and π/20 from 2607.20867, η/sinh η from 2611.04512, the N₄ series of 2504.11991 and the appendix of 2309.07236.

**Predictions:** none worth logging. Nothing here could be observed.

## What to do next

1. **Get a fresh referee for result 1.** It's the only part that corrects a published claim. If it holds, telling the authors could help them, because later papers cite that estimate.
2. Update the registry: Q0292, Q0299 and Q0310 answered as above, Q0311 mostly known through 1701.04122, and Q0293 and Q0295 partly.
3. Don't write a paper. Every general statement is known, and we found no earlier example only of these: the self-contradiction in result 1, the time-domain form and 0.148 in result 2, and the direction factors in result 3.
