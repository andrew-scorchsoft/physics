# Check of the expanding-half example

By a fresh AI agent, 26 December 2026. It isn't the author or the referee, and isn't a human specialist. **Nobody has refereed the proofs below.** It checks claim 6 of [REFEREE.md](REFEREE.md). Units H = c = hbar = 1 unless stated.

## Verdict: the example holds, but it is much weaker than it sounds

1. **The example works.** On the expanding half alone, a causal classical record can respond to a traceless spin-2 source, with finite decoherence that the de Sitter group leaves alone. I tried to break it and couldn't. PROVED, by a shorter route than the referee's (section 2).
2. **"Not exponentially suppressed" is true only for sources that shake faster than light can cross their pattern** (frequency above ck). The referee's test packet is one of these. For matter in steady motion slower than light, the response *is* suppressed, by exp(-k/2H) at rest. PROVED for the named family of kernels, whatever the packet, device or noise (section 3).
3. **"Invariant" covers the decoherence only.** The example's noise picks out a cosmic frame, and it has to. If the noise is finite and invariant too, the spin-2 response is exactly zero even on the expanding half. PROVED for the same family (section 4).
4. **So, with a beginning, the exact no-go fails but the practical one survives.** Such a theory can't have Einstein's ordinary response at laboratory scale.

"The named family" means mixtures of the known unitary spin-2 kernels, with at most power growth in the mass. That every invariant D belongs to it is still a CONJECTURE (README claim 5). Items 2 and 3 depend on that. Item 1 doesn't.

## 1. What I expected before reading the construction

I had seen the README and the claim, not the example. I argued as follows.

Fix a comoving wavenumber k and let tau = -eta > 0, so x = k tau is the physical wavenumber in units of H, falling towards 0 in the far future. Massive waves are tau^{3/2} K_{i nu}(±ix), and

K_{i nu}(ix) = integral from 0 to infinity of exp(-ix cosh s) cos(nu s) ds.

So in conformal time every such wave has frequency |omega| = k cosh s >= k. **D is blind to frequencies below k.** A response bounded by D is therefore a function with a gap in its spectrum.

- *Full space or flat space:* causality makes that function vanish for ever after the record. A function with a gap can't do that unless it is zero.
- *Expanding half:* the future is only a finite stretch 0 < x < x0. Vanishing there is allowed. So **an example should exist**.
- *But at a price:* vanishing on a stretch of length x0 should force what lies in the gap down to about exp(-x0/2).

The referee's test packet moves along its light-like track with frequency 1.06k, just above the gap, so its result didn't settle the ordinary case.

## 2. Trying to break the example

| Attack | Result |
| --- | --- |
| Are the kernels positive, for all helicities? | **Yes, by construction.** W(b, b) is the integral over the boundary at infinity of \|beta_ij\|^2, traceless part, with beta_ij the integral of b^{mu nu} B_i B_j (v ± i0)^{-7/2 - i nu} and v = X.xi. A sum of squares. No need for the referee's helicity-2 reduction. |
| Finite for **all** compact sources on the half? | **Yes.** The integrand falls like \|x'\|^{-6} at large x', so the boundary integral converges. Since the waves are eigenfunctions of Box, each power of Box moved onto b gains a factor nu^{-2}. So beta falls faster than any power of the mass, which beats the power-law weight. Sources with a trace are fine too. |
| Does the group leave D alone? | **Yes.** Rescaling xi by s multiplies the two beta factors by s^{2 - Delta} and s^{2 - Delta*} (together s), the two index contractions by s^{-4} and the measure by s^3. The product is 1. My code moves pairs of points by random boosts that don't preserve the half: agreement to 1e-7, with a planted failure caught. |
| Does "invariant" survive the cut? | For D, yes, as D(gb, gb) = D(b, b) whenever b and gb both fit in the half. D is just the full invariant form, restricted. For the noise, no. See section 4. |
| Is F conserved and traceless? | **Yes, for any profile G.** Exact algebra, all components, general connection. |
| Causal? | **Yes.** F lives in r^2 <= tau^2 - 2a tau, and the square root of that is at most tau - a. |
| Is g bounded by D? | **Yes, in every helicity at once.** Write v_+^s as [e^{i pi s}(v - i0)^s - e^{-i pi s}(v + i0)^s]/(2i sin(pi s)). After normalising the waves the coefficients are bounded by a constant times the Mellin transform of G, which falls faster than any power. Cauchy-Schwarz on the boundary does the rest. |
| Is the joint state positive? | **Yes, exactly when s^2 >= c/4.** Given the record, the matter state is exp(-[D - g^2/(4 s^2)]/2) times a product, and the bracket is a positive form. The code finds a negative eigenvalue below the threshold. |

I also built a second example from scratch: the transfer function exp(i w x0/2 - (x0/2) sqrt(1 - w^2)), times a smooth cut-off, with w = omega/k. It uses only |w| > 1, and vanishes on 0 < x < x0 to 1e-11.

**Limits of the example.** It is one number written down once, at one place, with nothing said about how it acts back on matter. Shifting and scaling it gives a whole field that respects the symmetries of the half. In the referee's version the record made at time tau0 comes from a device about half a Hubble length across. For a point-like device, the same construction (a = tau0) reacts only to sources at least **ln 2 Hubble times old, about 12 billion years**. I don't know whether that delay is unavoidable. OPEN.

## 3. How big can the response be?

**Theorem A. PROVED for the named family.** Take a record finished at conformal time tau0, so that sources at tau < tau0 can't affect it. Let g be a causal linear response with |g(b)|^2 <= D(b, b), and Phi(omega, k) its transfer function in conformal time. Then for |omega| < k

|Phi(omega, k)| <= P exp(-(k tau0/2) sqrt(1 - omega^2/k^2)),

where P grows at most like a power of k tau0, away from |omega| = k. Here k tau0 is the *physical* wavenumber at the record, over H.

*Proof.* At fixed k and helicity, g acts on x > 0 through a sum of waves x^p K_{i nu}(±ix). Each is analytic in one half-plane of complex x and falls there like exp(-|Im x|). So the sum continues to a tempered distribution T on the whole line whose transform vanishes for |w| < 1. Causality makes T zero on (0, x0). Split T = T_+ + T_-, supported in x >= x0 and x <= 0. The transform of T_+ is analytic for Im w > 0 and is O(exp(-x0 Im w)). That of T_- is analytic for Im w < 0. In the gap they are equal and opposite, so together they make one function Phi, analytic off the cuts |w| >= 1. Put Psi = Phi exp(-i w x0/2 + (x0/2) sqrt(1 - w^2)). The quantity Re sqrt(1 - w^2) - |Im w| lies between 0 and 1 and vanishes on the cuts. So at a distance of about x0^{-2} from the cuts Psi is bounded by powers of w and x0. Divide by a power of 2 + sqrt(1 - w^2), which has no zeros, and use the maximum principle. ∎

**It is sharp.** With equal weight for all masses, the largest causal response to a steady source can be computed directly as a least-squares distance:

| omega/k | Measured exponent per unit of k/H | Predicted |
| --- | --- | --- |
| 0 | -0.5002 | -0.5 |
| 0.5 | -0.4332 | -0.4330 |
| 0.8 | -0.3001 | -0.3000 |

A different mass weight, 1 + nu^2, changes the prefactor and tends to the same exponent (-0.45 over x0 = 12 to 24, and still steepening). The referee's own functional obeys the bound: its response to steady sources falls below exp(-k tau0/2) at every k tested.

**More noise doesn't help.** The same number is the D-distance d from the source to sources the record can't see. By the argument of Theorem 1, the overlap of the record's two laws is at least exp(-d^2/2), for any noise and any response. A theory may *have* Einstein's mean response, but then its noise hides it completely.

**In numbers** (H from the README's inputs, steady sources):

| Pattern | Suppressed by |
| --- | --- |
| 1 mm wavelength | 10^(-2.3e29) |
| 1/k = the Earth's radius (frame dragging) | 10^(-5.7e18) |
| 1 au wavelength | 10^(-1.5e15) |

So the static response kernel must be smooth on the Hubble scale. There is no 1/r in it.

**Two cautions.**

- A real experiment starts and stops. The switching puts some of the source above ck, and that part isn't covered by Theorem A. It is bounded by sqrt(D(b, b)), which for slow, smooth switching is tiny. This is the referee's correct point about packet widths.
- Sources above ck *can* get a prompt response. It fades as the horizon recedes. For a short packet at omega = 1.5k it falls from 0.80 of the maximum at k/H = 16 to 0.30 at 128. For my example, the delay is about (x0/4)(k/omega)^2/k at high frequency. That suggests a response within time T needs omega/ck above about 1/(2 sqrt(HT)): roughly 7e4 for a year, 4e8 for a second. This last scaling is an estimate, a CONJECTURE.

## 4. What if the noise is invariant too?

**Theorem B. PROVED for the named family, on the expanding half.** Suppose |G(a, b)|^2 <= 4 M(a, a) D(b, b), with G causal and M a finite noise form in the same family. Then G(a, b) = 0 for every traceless a and every b. So the mean Weyl curvature doesn't respond to matter. D need only be finite, and G needn't be symmetric.

*Proof.* Fix the source b and vary the record a. The map a -> G(a, b) is bounded by M, so at each k it is a wave sum with a gap, as in Theorem A. Causality makes it vanish for every record made *before* the source, all the way back to the beginning at x = infinity. Its continuation T is then supported on a half-line, so its transform is the boundary value of a function analytic in a half-plane. That vanishes on an interval, so it is zero. ∎

So this is the same no-go, run backwards. The past of the expanding half is infinite in conformal time, even though its future isn't. **In any such theory with a response, the noise must single out a cosmic frame, or be infinite.** This settles what the referee left open ("whether such a response can also share the symmetry"), for this family: the response alone may, but not together with finite noise.

A numerical check (section 4 of `gap.py`): the allowed response falls as 0.84, 0.61, 0.36, 0.23 when the beginning is pushed back from x = 4 to 128.

## 5. The bigger question

**Does a beginning defeat the no-go against non-quantum gravity?**

- *In flat space, no.* The future is still endless, so a later source can still undo any record. The gap argument then gives zero whatever the start date. PROVED, for finite decoherence built from timelike and lightlike momenta that stays the same for ever.
- *In a de Sitter universe with a beginning (the expanding half), the exact statement fails.* It takes both things together: a horizon that shortens the future, and no earlier half in which the undoing source could sit.
- *What survives:* no detectable response to steady matter finer than the horizon, and no spin-2 response at all if the noise is finite and respects the symmetry.

**Could it have Einstein's ordinary response in a laboratory?** No, within these assumptions. The Newtonian and frame-dragging parts come from matter moving slower than light, and those are the suppressed ones. What is left is weak or strange: smooth effects on the scale of the horizon, or very late answers to very fast shaking. Gravitational waves are on the border (omega = ck). In my examples they would arrive smeared and billions of years late.

**What this doesn't cover.** Our universe isn't de Sitter: it had other eras and contains matter, and an invariance that was never exact can't be used this way. A theory with a preferred frame from the start, with infinite decoherence, or with a D outside the family is untouched. So is the trace, which can respond freely. None of this shows gravity is quantum.

## 6. What should change

README.md was updated to follow the referee while I was working. These points are about the updated text.

1. Claim 6: the example stands. Move it from NUMERICAL to PROVED once someone else has read section 2. Add that it isn't suppressed only for sources above ck, that its noise picks out a frame, and that finite invariant noise would forbid it (Theorem B).
2. "It couldn't give a force that depends on where things are within a laboratory" is now marked FALSE as an inference, with "we don't know whether such a force is possible". It *was* a bad inference from claim 4. But **the statement is right for matter in steady motion slower than light**, by Theorem A. Say both.
3. "Any response to fine detail is suppressed like this": still FALSE as written. True for steady sources, and then the exponent does come from the horizon, not from the packet.
4. "The packet's amplitude tends to a non-zero number as the horizon recedes" (REFEREE.md, claim 4) is right about the decoherence, not about the causal response. For a packet of fixed length at omega = 0.5k, the prompt response falls from 0.35 of the maximum at k/H = 16 to 0.03 at 128. So the flat-space zero does come back. NUMERICAL.
5. "A universe with a beginning may leave classical gravity more room" is too hopeful. The room is real, but Einstein's laboratory gravity doesn't fit in it.

**Weakest points.** Claim 5 (the family) is the main one. After that: the maximum-principle step in Theorem A, checked by me only, though the numbers agree to three digits; the prompt-response estimate, which isn't a proof; and Theorem A's constants, which I haven't worked out.

**What would change our mind.** A finite invariant D on the half that sees frequencies below ck, or a causal response that beats the exponents in section 3.

## Check it

```bash
cd half-check
OMP_NUM_THREADS=1 python gap.py       # about 10 seconds
OMP_NUM_THREADS=1 python example.py   # about 25 seconds
```

Needs NumPy, SciPy and SymPy. No code is shared with `referee/` or `scripts/`. The first version of `gap.py` failed its own test: its trial sources couldn't form a step at x0, which hid the exponential. A better basis fixed it, and the exponent it then gave had been predicted beforehand.

## Earlier work

Four web searches on 26 December 2026: classical-quantum gravity with de Sitter-invariant decoherence; Reeh-Schlieder and timelike tube theorems on the expanding patch; prediction of stationary Gaussian processes with a spectral gap; postquantum gravity in an expanding universe. We found no earlier example of Theorems A and B in this setting. I read search results only and opened no papers. The gap tool itself (a function with a spectral gap can't vanish on a half-line) is standard, and the bound in Theorem A may well be KNOWN in prediction theory or complex analysis under another name. Not searched: GitHub, or papers citing the closest ones.
