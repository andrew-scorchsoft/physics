# Does the frozen rule work in an expanding universe?

*29 December 2026. AI work by one agent. **Nobody has refereed it**, and no specialist has checked it. The kill tests in [KILL.md](KILL.md) were written before any run. Random webs only.*

> **Added 29 December 2026, after [the referee's report](../referee-6/REPORT.md).** The five drift numbers are right. "Any rule for one constant mass that reads only the count fails the same way" is FALSE as written: it's true of Gravity 13's two rules, but a counting rule told a constant H does better in 2D. **That rule isn't "exact and quiet" either, as this report says. FALSE:** [its average is right only for Hτ below about 7.67, and its mean square is infinite](../oscillating/README.md#the-de-sitter-kernel-isnt-exact-for-ever-or-quiet). The phase formula holds only when mτ is well above 5 and Hτ is small. "2D radiation" means a scale factor growing as the square root of time.

## Verdict

**No. It dies on paper, before the mass even changes.**

The rule tells the time by counting points, so it measures volume. In a curved universe, volume and elapsed time drift apart. The wave's phase is mass × time, so for a heavy particle a tiny drift ruins it.

- **How fast.** In four dimensions the phase is 1 radian out after about (40/mH²)^{1/3} in the radiation era. That's far less than the age of the universe, 1/H. The error grows as time cubed at first, and in step with time later.
- **At the electroweak switch-on** it's 1 radian out after 4×10⁻¹⁶ s for the Higgs. The universe was then 9×10⁻¹² s old, about 22,000 times older.
- **It isn't only the frozen rule.** Any rule for one constant mass that reads only the count fails the same way. That includes the quiet rules of Gravity 13.

**Two repairs, neither a full answer.**

1. **Tell the rule the curvature.** In 2D de Sitter space (steady exponential growth) there's an exact kernel, and the frozen rule built on it is exact and quiet. It needs H as an input, and works only when H never changes.
2. **Use the longest chain as the clock.** It uses the order alone, and gets the phase right as the web gets denser. In 2D its own jitter spoils it at about the time the step-by-step rule's noise takes over, so it gains almost nothing. In 4D it should do far better, on paper only.

**One surprise: a stronger no-go.** In 2D the step-by-step rule, the noisy one, is the *only* rule that's exactly right on average on every nearly flat web. So exact and quiet can't go together there, even for one constant mass. Proof in [THEOREM.md](THEOREM.md), unchecked.

This doesn't meet the project's bar.

## Kill tests

| Test | Result | Label |
| --- | --- | --- |
| **X1. Constant mass** | **Killed.** Phase error m(τ_V − τ), with τ_V the time that flat space would give for the same volume | PROVED for the volume formula in de Sitter 2D. NUMERICAL elsewhere |
| **X2. Real numbers** | **Killed.** See the table below | Arithmetic from X1 |
| **X3. Curvature as a label** | **Passes in 2D de Sitter space only** | Average PROVED. Quiet: NUMERICAL |
| **X4. Longest chain** | **Phase passes. Noise fails in 2D**: it isn't below the step-by-step rule's at high density | NUMERICAL |
| **X5. Can any rule do it?** | **Not exactly, in 2D**, if it must be right on all nearly flat webs | PROVED, unchecked |

## 1. How wrong the count is

Write τ_V = τ(1 + cH²τ²) for short times, with H taken half way ([phase.py](phase.py), [phase.txt](phase.txt)). The phase is out by mcH²τ³.

| Universe | c in 2D | c in 4D |
| --- | --- | --- |
| De Sitter | −1/48 | −1/24 |
| Radiation | +1/48 | +1/40 |
| Matter | | +1/120 |
| Ours today | | −0.026 |

The volume formula is KNOWN ([Gibbons and Solodukhin](https://arxiv.org/abs/hep-th/0703098)). So is the point that one big diamond is a biased clock (Xu, [2607.26672](https://arxiv.org/abs/2607.26672), section 17.4, which has no waves in it). We integrated the volumes separately, and they agree with these fractions.

**It never recovers.** From near the big bang, τ_V/τ in 4D settles at 1.09. In de Sitter space it's 0.87 after 2 Hubble times and 0.40 after 10.

| Case (4D) | 1 radian out after |
| --- | --- |
| Higgs, at the electroweak switch-on | 4×10⁻¹⁶ s, or 5×10⁻⁵ of the universe's age then |
| Top quark, same | 4×10⁻¹⁶ s |
| Electron's final mass, same | 3×10⁻¹⁴ s, or 0.3% of the age |
| Electron mass today, from expansion alone | 2.5 days |
| Electron mass inside matter as dense as the Earth, even throughout | 4×10⁻⁵ s |

These are toy waves with those masses, not real electrons. Over one age of the universe after the switch, the Higgs phase would be out by about 5×10¹² radians. The Higgs field takes about that long to switch on, so the rule is useless there.

**Changing the mass doesn't help.** Every hop in the frozen rule uses the same faulty clock.

## 2. The step-by-step rule is right, and noisy

In 2D it's exactly right on average on any curved web (KNOWN as an argument by [X, Dowker and Surya](https://arxiv.org/abs/1701.07212), section 3.1). Each stop uses the local density, so it never needs a clock. Its mean square is W = G² + (m⁴/ρ)∫G²W dV in any 2D spacetime, with G the true wave there.

At fixed density, in a 2D radiation universe, with mass² = 0.5 × density ([growth.txt](growth.txt)). Scatter is divided by the flat size of the wave:

| Time | 2 | 4 | 8 | 12 |
| --- | --- | --- | --- | --- |
| Step by step | 3.8 | 16 | 230 | 3,300 |
| Counts only | 0.4 | 0.2 | 0.5 | 0.2 |
| Chain clock | 0.6 | 0.7 | 0.7 | 0.7 |
| With a switch: step by step | 2.5 | 6.7 | 44 | 280 |
| With a switch: counts only | 1.0 | 1.5 | 2.0 | 2.3 |
| With a switch: chain clock | 1.3 | 1.8 | 2.5 | 3.2 |

So the frozen rule **stays quiet** in an expanding universe. It's just wrong.

## 3. Repair one: a kernel that knows H

**PROVED (short proof, unchecked), 2D de Sitter.** There the true wave depends only on elapsed time, so only on volume V. It's

g(V) = ½F(−ν, ν+1; 1; 1−e^{H²V/2}), with ν(ν+1) = −m²/H².

Put c_k = Π_{i<k}(i(i+1) + m²/H²)/k!². Let Δ^k be the k-th difference of xⁿ at x = 1, in steps of H²/2ρ. The kernel **k(n) = ½Σ_{k≤n}(−1)^k c_k Δ^k** has average g(V). *Proof:* the average of (1 + iε)^N is e^{iερV}, so Δ^k averages to (e^{H²V/2} − 1)^k. The sum of absolute values has a finite mean.

Put k(n) in the frozen rule in place of k_μ. The proof of [Theorem A](../check-repairs/THEOREMS.md) then goes through word for word, with this g for the uniform wave. **So the frozen rule is exact in 2D de Sitter space for every bounded μ ≥ 0.**

Check, 20,000 webs of about 694 points, H = 1, time 2 ([desitter_kernel.txt](desitter_kernel.txt)):

| | True | Exact kernel | Counts only | Step by step |
| --- | --- | --- | --- | --- |
| Mass 10: average | 0.0628 | 0.0629(1) | 0.0485(2) | 0.0639(8) |
| Mass 10: scatter | | 0.013 | 0.028 | 0.110 |
| Mass 7 to 10 half way: average | −0.0718 | −0.0716(3) | −0.1903(4) | −0.0714(6) |
| Mass 7 to 10: scatter | | 0.047 | 0.053 | 0.082 |

**Catch:** H has to be supplied. The proof needs H constant, so it doesn't cover the radiation era.

## 4. Repair two: the longest chain

The longest chain between two events measures elapsed time in a smooth spacetime (KNOWN). So use ½J₀(mτ̂), with τ̂ from the chain's length and its known average shortfall. A second version corrects the size with (2V/τ̂²)², which matches de Sitter space at first order. That power is our choice.

Error of the average, then scatter, both over the size of the true wave. Eight end times that span one period, mass 20, elapsed time about 2 ([scan.txt](scan.txt)):

| Case | Points | Step by step | Counts only | Chain + volume |
| --- | --- | --- | --- | --- |
| De Sitter, one mass | 7,000 | 0.0, 2.0 | **2.45**, 0.30 | 0.37, 0.81 |
| | 69,000 | 0.0, 0.45 | **2.45**, 0.09 | 0.09, 0.44 |
| De Sitter, 14 to 20 | 69,000 | 0.0, 0.35 | **1.61**, 0.35 | 0.08, 0.79 |
| Radiation, one mass | 86,000 | 0.0, 0.40 | **1.16**, 0.06 | 0.14, 0.36 |
| Radiation, 14 to 20 | 86,000 | 0.0, 0.29 | **0.57**, 0.19 | 0.08, 0.68 |
| Radiation, 2 to 20 | 86,000 | 0.0, 0.26 | **0.22**, 0.49 | 0.24, 1.10 |

- **More points don't cure the counts.** Its error is the same at every density. The chain's mostly shrinks. The last row doesn't, and at 9,000 points it was 0.09, so that case isn't settled.
- **But with this many points, the step-by-step rule is better than the chain.** The chain only stays bounded later, when its average has already faded away.
- **Why, in 2D.** The chain's jitter makes the phase 1 radian uncertain at about 5.5ρ/m³. The step-by-step noise grows like e^{m³τ/4ρ} in mean square, so it has passed one e-fold by then. **Both limits scale the same way.** ESTIMATE, from the known spread of longest chains in 2D.

**In four dimensions, on paper:**

- **The phase is right.** The averaged chain rule changes sign where the true wave does, in de Sitter and radiation universes. The count's phase is out by 6.9 and 1.85 radians by the end ([four_d.txt](four_d.txt)). NUMERICAL, one constant mass, infinite density.
- **The size is wrong.** After about 2 Hubble times in de Sitter space it's nearly 3 times too big. In the radiation run it's about 1.8 times too small.
- **The jitter is tiny.** The spread of the longest chain grows roughly as time^0.17 ([K03](../../dominoes/k03/REPORT.md)). Stretched by 30 powers of ten at Planck density, that's about 10⁻¹² radians for the Higgs at the switch-on, and 5×10⁻¹³ for an electron over the age of the universe. **CONJECTURE.** The step-by-step rule lasts minutes.
- **Nobody has run it on a web in 4D**, or worked out its average after a switch. The part on the light cone still has the strength error found in [web-waves](../../web-waves/README.md).

**What we didn't build.** Cutting an interval into short pieces, each with a fair number of points, should give a steadier clock than single steps (Xu proves the version without points). Reading curvature from order patterns has a proved limit in [web-waves](../../web-waves/checks/check-2.md). Composing waves over short hops brings back the noise, and Theorem 1 says why in 2D.

## 5. The electroweak switch-on, with a curved-space rate

Section 5 of [realism](../realism/REPORT.md) used a flat-space growth rate. In 4D a hop is nearly light-like, so we can put its strength in an expanding universe into the same sum. At leading order the total noise, times the scale factor a, obeys

f″ = κ²a²f (conformal time), with κ = 0.255|δm²|ℓ, the flat rate.

This is exact at that order in de Sitter space, and off by up to a factor of about 2 in the radiation era, where we solved the full sum. **So noise can't grow until κ passes the expansion rate.** ESTIMATE: leading order, links as hops, one reading.

| Mass settling after the switch, to 1 s | Flat-rate exponent | Curved: mean square goes up by |
| --- | --- | --- |
| Higgs | 0.12 | 0.2% |
| Top | 0.23 | 0.8% |

**So noise was never the trouble at the switch-on, and now it's smaller still. The average is the trouble.** A rule needs a true clock there, not a quieter kernel.

## How it was checked

| Check | Result |
| --- | --- |
| 2D wave solver against the closed form in de Sitter space | 0.06277 both |
| De Sitter kernel summed over the Poisson law | Agrees to 13 digits at four times |
| Step-by-step averages against the exact wave | Within errors at high density, all cases |
| Small-time coefficients | 0.2% to 0.5% from the fractions above |
| Theorem 1's mechanism | [THEOREM.md](THEOREM.md): agrees at two settings, the third not fully converged |

One run of the scan stopped with no output, and ran normally when repeated. We didn't find out why. There's only one web program, written by the agent who proposed the repairs.

## Weakest steps

1. **Theorem 1 and the de Sitter kernel have had no referee.** Theorem 1 hasn't had a full search either. Two quick searches found nothing, and a statistician may call it a textbook step.
2. **The 4D chain clock is only an average for one constant mass**, plus a jitter law stretched far beyond the runs.
3. **The curved noise rate is leading order**, with no simulation.
4. **At low density the step-by-step averages have huge errors**, so those rows say nothing about its bias.

## What this leaves open

- **In four dimensions, does the frozen rule with the longest chain as its clock carry a wave through a mass switch on curved webs?** It's the one order-only candidate left. It fails if the average after a switch doesn't settle as density rises.
- **How much error must a quiet rule accept on nearly flat webs?** Theorem 1 covers exact averages only. A bound that allows a small error would say whether a useful quiet rule can exist in 2D.
- **What does Theorem 1 become in 4D for a blurred source and detector?** Theorem 2 is for two points, and needs bumps finer than the web.
