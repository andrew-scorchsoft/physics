# Does Vaidhyanathan and Milburn's theory escape our claim?

**27 December 2026. One AI agent. Nobody has refereed it, and no specialist has checked it.** The paper is "Lorentz invariant master equation for quantum systems", [2512.19346](https://arxiv.org/abs/2512.19346). I read all of version 1, the only version, in its PDF and LaTeX. Our claim is in [PROOF.md](PROOF.md).

## Verdict

**It's not a counterexample, and it doesn't contradict us.** Section XIV is an outline. It gives no average pull and works out no vacuum rate. Here is each way I found to read or complete it:

| Reading | Average pull | Vacuum pair rate | Label |
| --- | --- | --- | --- |
| **Section XIV as printed**, local kernels | None is written down | **Infinite** if there's any decoherence, with or without gravity | PROVED at lowest order |
| Einstein's average added, and noise smeared by the clock | Relativistic | **Infinite.** This is our theorem | PROVED at lowest order |
| The clock smears pull and noise alike, as in their eqs (40) to (44) | **Has the clock's frame** | **Finite** at order G | NUMERICAL, for one example |
| Their quantum environment, no classical record (sections V to XII) | Can be relativistic, eq (34) | Zero in the exact model. Finite and not zero in eq (26) with a finite clock | Outside our setting |
| A cold monitor tied to the record (my construction, not theirs) | Any pull you like, for one oscillator. Not shown for a field | **As small as you like** | Excluded by our rule on independent noise |

The third row is what our claim predicts: a finite glow, with the frame in the average pull. The last row is my best try at breaking the claim. It gets through only where the rule on independent noise is dropped, so **that rule carries real weight**.

**A fair reading of the paper.** Its aim is a general one, irreversible quantum dynamics. Its clock does regulate the vacuum, as the abstract says, when it's used. It's open about the frame: it says that the memoryless vacuum limit "reintroduces explicit dependence on the geometric normal" (section XV). My one disagreement is with a paragraph of section XIV, below.

## 1. What section XIV has in it

It says "We now outline how to promote the scalar clock to a dynamical classical field". The state of matter and classical fields z (the clock C, its momentum, "and possibly metric degrees of freedom") is Y. Equations (75) to (77) are

  dY/dSigma(x) = -i[H_S, Y] - d_z(D1 Y) + (1/2) d_z d_z(D2 Y) + D0 (L Y L⁺ - (1/2){L⁺L, Y}).

- **Noise.** D2 shakes the classical fields and D0 destroys coherence. Both are "local classical kernels", D0 and D2 ~ delta³(x - y).
- **Average pull: stated, not derived.** D1 is called "backaction", but no form is given. As printed it depends on z alone, so matter doesn't act on the classical fields. H_S isn't shown to depend on z either, so matter doesn't feel them. In the framework it cites ([2203.01982](https://arxiv.org/abs/2203.01982), section on the trade-off), back-reaction comes with the operators L, and H depends on z. I assume that's what is meant.
- **The trade-off**, eq (78), is quoted from that paper. There the variance grows as 2 D2. Here (76) has it growing as D2, so the 2 in (78) should be 1. It changes nothing below.

## 2. As printed, the vacuum glows without limit

Suppose, as printed, that H_S doesn't depend on z. Start in the vacuum, add up over z, and call the result rho. The D1 and D2 terms are total derivatives, so they vanish:

  drho/dSigma(x) = -i[H_S, rho] + <D0> (L rho L⁺ - (1/2){L⁺L, rho}).

A step of clock time times delta³ on the surface is delta⁴. **So for a scalar L with constant D0, this is exactly the relativistic white noise that Diósi warns about.** The clock's direction has dropped out. The pair rate from the vacuum is

  <D0> <0|L⁺ P_pairs L|0> at a single point = <D0> ∫ d⁴P/(2 pi)⁴ R(s).

Take a scalar chi of mass m with L = m² chi², the trace that gravity feels. Then R = m⁴ sqrt(1 - 4m²/s)/(4 pi), and with energies below W

  **rate → <D0> m⁴ W⁴/(192 pi⁴), which has no limit.**

`rates.py` finds this two ways. `lattice.py` evolves the field itself under noise on a lattice and agrees with the same formula in one dimension, to 1% or so.

- **L that uses the clock's direction,** such as T_ab n^a n^b, doesn't help. A local operator still has no limit on energy.
- **Letting H_S depend on z** adds the record's own noise. If D0's noise is independent of it, the glow only grows.
- **The way out is D0 = 0.** Then (78) forces D1 = 0, and there's no pull.

**Where I disagree.** Section XIV says it "avoids the relativistic quantum white-noise pathology discussed by Diósi", because "the diffusion is carried by the classical sector". But D0 acts on matter whatever the classical sector does. With the local kernels it names two paragraphs earlier, the problem is still there. The clock's smearing isn't in (75) to (77). It would have to be put in.

## 3. Where does the clock's frame go?

**The clock's state always picks a frame (PROVED).** Suppose that C's gradient is timelike at each point, as the construction needs, and that C's state looks the same to every observer. Then the chance that n lies in some region is the same for every boost of that region. Infinitely many boosted copies don't overlap, so each has chance zero. The chances can't then add up to one. So the state isn't the same to every observer. In a relativistic vacuum C has no average slope at all, and its level sets aren't surfaces of equal time.

"Form covariance" in the paper means that the equations keep their shape if n is boosted too. Our "relativistic average" is stronger. It means that no n is left in F.

**Averaging over clocks doesn't help (PROVED at lowest order).** For each clock history, inequality (1) of PROOF.md gives W >= |F| - Im F. The absolute value of an average is no bigger than the average of the absolute values. So the averages obey it too. If the frames wash out of the average pull, the glow is infinite again.

**So everything depends on where n is put.** The paper doesn't say for gravity. For a quantum environment it does, in section IX C. Its smeared noise (40) and force (42) both run along n. In momentum, with its Gaussian clock, (42) reads

  Gamma_sigma(P) = Gamma(P) x 4 pi sigma² exp(-2 sigma² (P·n)²).

**The average there carries the clock's frame.** It fades for changes faster than 1/sigma as the clock sees them. It also reaches slightly outside the light cone, and before the source, by times of order sigma.

| Choice, m = 1, F = g/s | Vacuum pair rate, `rates.py` |
| --- | --- |
| Relativistic average, least noise, boosts up to rapidity 2, 4, 8, 16 | 0.7, 46, 1.4 x 10⁵, 1.2 x 10¹² times g: infinite |
| Relativistic average, D0 smeared by the clock (sigma = 1), energy below 4, 6, 8, 10 | 0.2, 1 x 10⁴, 2 x 10¹⁰, 2 x 10¹⁸ times g: worse |
| Both smeared, sigma = 0.1, 0.3, 1 | 9 x 10^-3, 1 x 10^-4, 2 x 10^-10 times g: **finite** |

In the second row, making D0 quiet at high energy forces the record's noise up: M >= F²/(4 D0). Matter feels that noise.

**Which of our assumptions fails in the finite case?** The covariance of the average. With a Gaussian clock, causality fails too, over times of order sigma. Memory and flat space aren't the issue. I haven't checked order G².

## 4. The clock's own noise

- If D2 ~ delta³ acts on C directly, the spread of its slope is D2 x time x ∫ d³k k²/(2 pi)³. That's infinite at once, so C stops being a clock.
- If it acts on C's momentum, and C obeys a wave equation, the slope averaged over a length l still wanders by about D2 x time/l³. The noise in C then comes from white noise through a relativistic response. If matter feels C, that glows without limit as well.
- With the paper's ideal clock, H = pi, noise in pi leaves C alone. The frame is then simply the starting surface.
- Slow tilts of n don't change a finite rate, since pairs per unit four-volume is the same for any n. **For tilts faster than 1/sigma the paper gives no rule, so I can't settle it.**

## 5. Trying to make it a counterexample

**The quantum environment.** Equation (34) has a relativistic, causal average, and a cold vacuum. But its noise doesn't commute with itself (36), so it's a quantum mediator, not a record. That's the known way out.

**Their "no vacuum excitation".** After (69) the paper says "no vacuum excitation (no heating) occurs" for an ideal clock. That holds if A_omega splits energies over all of space. Section VI A rejects that split because it "generally violates microcausality", and Remark 1 puts A_omega in a local algebra. By the Reeh-Schlieder theorem, no local operator except zero annihilates the vacuum. So with the paper's own local operators, a cold environment still makes jumps. With a finite clock, (63) gives a finite rate even with the global split: 6 x 10^-9 at sigma m = 1, for one choice of masses. Its size isn't fixed, because going from (7) to (12) turns an integral over spacetime into one over time, and a volume goes missing. (I read omega as energy gained by matter, as the paper's heat-bath relation needs. Definition 1 has the opposite sign.)

**A cold monitor.** Equation (77) allows L that isn't Hermitian, so let L be a lowering operator b. Take one oscillator, L = sqrt(g) b, and feed the record back with a pull K. `cold_record.py` builds each step from scratch:

| g, with K = 1 | Glow, reading x directly | Glow, reading with b |
| --- | --- | --- |
| 0.5 | 0.50 (the floor, K/2) | 0.50 |
| 4 | 2.03 | 0.0625 |
| 64 | 32 | 0.004 |

The record's average pull is the same throughout, and the glow falls as K²/(4g). **This beats the floor of Lemma 1,** at the price of heavy damping. It works because the monitor's own kick on matter is tied to the record's noise and cancels it. It's a second example of the hole that the [final referee](REFEREE-FINAL.md#2-the-counterexample-hunt) found, and the rule on independent noise excludes it.

Could it be a completion of section XIV? Not with its stated assumptions. For a field, "lowering" needs energies split over all space, and for spacelike P it needs n as well. Section XIV assumes local, microcausal densities. By Reeh-Schlieder those can't lower the vacuum to nothing.

**What this says about our claim.** Our rule on independent noise isn't a technicality. A physicist who builds gravity from monitoring and feedback would naturally ask about cold monitors. The write-up should name them.

## 6. What would change our mind

The paper would be a counterexample if its authors wrote down all of these, and the result had finite glow:

1. D1 and H_S(z) with an average response that depends on p² alone.
2. D0 and D2 that obey the corrected (78), with the clock's smearing in them.
3. Other noise that's independent of the record.

By Lemma 1 we don't think that's possible at order G. To settle the paper itself, only one choice is needed: **does w_sigma smear the drift D1, or only D0 and D2?** If it smears D1, the average has a frame, and the paper is a possible example of the way out that we say is left. If not, the glow is infinite.

## 7. What it leaves open

- Can the third row be made to work for gravity? It needs a causal clock smearing that keeps Newton's force and light bending, and stays dark at order G² too.
- Can a cold monitor give a relativistic average for a field, with local operators? If so, the claim's weak spot is the rule on independent noise.

## Code

`vm-code/`, with outputs alongside. `rates.py` has the integrals, `lattice.py` the field evolution, and `cold_record.py` the monitor. They take under a minute.
