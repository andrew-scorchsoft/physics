# Log for the attack on T05-34

All entries are dated 2026-12-26, in the order they happened.

## 1. Attacks written down after reading only the README statements

I read the README of wave-1/t05-34 (claims A, A1, A4 and the limits) and wrote these before opening PROOF.md.

1. **Finite noise.** The README lists infinite metric noise as an escape. Is it one? If the decoherence of spin-2 sources lives only on timelike momentum, a second source applied *later* might undo it completely. Then an earlier record can't exist, however noisy it is.
2. **Growth of the noise.** "Grows like a power of time" looks like a convenience. A theory with exponentially growing noise might escape.
3. **Decoherence that depends on both branches, not just on their difference.** A frame could come from the matter itself, for example from its total momentum. That needs no extra field and treats all observers alike.
4. **Light bending.** The average metric is conformally flat *at linear order*. A metric built from a scalar and its gradient isn't, and it bends light.
5. **Force that isn't carried by the metric.** Nothing stops a direct quantum interaction as well.
6. **Theories that are non-linear in the quantum state** (semiclassical and stochastic gravity) keep no record of the branch at all.
7. **Infrared, contact and light-cone terms**, p = 0 in particular.
8. **The definition of "classical"**: is complete positivity used only for sources that can exist?

Jumpy noise and de Sitter space belong to two other wave-2 agents (t05-107 and t05-106), so I'm leaving them alone.

## 2. Reading PROOF.md and searching

Attack 1 looks right, and it cuts both ways. It removes an escape the README lists, and it proves the result with fewer assumptions.

- Traceless sources lose coherence only through timelike momentum (Theorem A, steps 1 to 3). At wavenumber k, that is a noise spectrum with a gap, |w| < k.
- Prediction theory (Szego, Krein) says a stationary process with a gap in its spectrum is fixed by its own future. So a later source can undo the decoherence of an earlier one as completely as you like.
- If coherence can come back later, no classical record can have been made earlier. Nothing here mentions the size of the metric noise.

Searched on arXiv and the web, 2026-12-26: covariant classical-quantum no-go, spacelike momentum, trace only; postquantum gravity (newest submissions listed); recoherence and gravity; Szego condition and classical records; causal unravelling of non-Markovian decoherence; false loss of coherence; Lorentz-invariant random field, future determines past, Reeh-Schlieder; scalar gravity with a disformal metric.

Opened, and what matters:

- Oppenheim and Sajjad 2605.05375v2, section IV and appendix C. Repair (b) is "to restrict the kernel to time-like p". They also say "zero weight on k^2 >= w^2 implies infinite diffusion in that region". So infinite noise is a route on the table, not a straw man.
- Novello and others 1212.0770v2. A scalar on flat space whose metric is a eta + b dPhi dPhi. Eq (27) is the Schwarzschild metric. **It bends light.**
- Unruh 1110.2199. "False loss of coherence": a static field dresses a charge without a lasting loss of coherence.
- Weller-Davies 2402.17024. Classical scalar plus *quantum* gravity.
- Diosi 2501.18486v2, Tilloy and Diosi 1706.01856, Kafri, Taylor and Milburn 1401.0946, Hu and Verdaguer 0802.0658, Oppenheim 1811.03116v3. Used for the table of who escapes.
- Krasovsky math/0401256v2, for Widom's formula, used as a tool check.

No page failed to open. Diosi's 2026 Vienna talk wasn't looked for again.

## 3. Kill tests, written before running them

**K1, for the new theorem.** Take one wavenumber k, an early pulse, and the best possible later correction lasting a time tau. The theorem needs the leftover decoherence to fall to zero as tau grows.
- It dies if the leftover levels off above zero.
- Planted failures: noise with no gap must leave everything (ratio 1). Noise with a small floor e inside the gap must level off at the value Szego's formula gives, e^(gap fraction).
- Tool check: reproduce Widom's formula for Toeplitz determinants on an arc.

**K2, for "no light bending".** Compute the bending from a metric built from a trace-sourced scalar and its gradient. The inference from "trace only" to "no bending" dies outside linear response if this gives a non-zero angle. Planted case: a conformally flat metric must give zero.

**K3, for "infinite decoherence would wipe out interference".** Build an explicit covariant spin-2 theory whose noise uses the matter's own total momentum as its frame. The inference dies if it is positive, covariant and leaves finite decoherence between two arms. Planted failure: the same formula with a fixed frame must fail the boost test.

## 4. Outcomes

- **Tool check.** Widom's formula reproduced: ratio 1.0000248 at n = 60.
- **K1: Theorem 1 survives.** For a one-step pulse, the leftover is 1.1e-9 after 80 steps and falls at the predicted rate cos^2(a/2). Both planted cases behaved: no gap leaves everything, and a floor levels off at Szego's value.
- **Two false alarms on the first run.** The floor case was still 3% above its limit after 80 steps. It approaches like 1/n, which the test now checks. The smooth pulse fell much more slowly than I had asked for (0.36 at k tau = 15). Longer runs with two step sizes agree and keep falling: 0.19 at 20, 0.09 to 0.10 at 30, about 0.05 at 50, 0.038 at 60. The theorem says it reaches zero, but it can take long, so that's now under Limits.
- **K2: "trace only, so no light bending" is dead outside linear response.** The angle is 4GM/b. The conformally flat plant gives zero.
- **K3: "infinite decoherence means no interference" is dead** unless decoherence depends on one difference only. The planted fixed frame failed the boost test, as it should.
- **Theorem A, A1 and A4 as stated: not broken.**

## 5. Further searches after the result was in its final form

Terms: Wick square of a Lorentz-invariant classical field; later intervention restores coherence so no classical record; infinite diffusion spin-2. Nothing closer found. The second search turned up hybrid van Hove theory (2609.31209, opened), whose classical quantities don't commute, so it is in the table of escapes.

## 6. State at the end

Theorem 1 and Propositions 3 to 5 are proved on paper by an AI, with no referee. The part most worth attacking is step 4 of Theorem 1 and the assumption of one D for every pair of sources. Suggested edits for whoever owns the wave-1 pages and the registry: R31's "finite noise" can be dropped if the bound holds for all pairs, "Infinite metric noise is an escape on paper" should be corrected, and light bending should always be tied to linear response.

## 7. After the referee's report (26 December 2026)

An AI referee read everything line by line and wrote REFEREE.md. The main theorem holds. Each correction was checked before it was made.

- **Gravity Probe B.** Redid the sum: 37.2 / sqrt(7.2^2 + s^2) falls to 5 at s = 1.9 and to 1.96 at s = 17.6. "Excluded however noisy" is FALSE. README and PROOF section 4 now say so, and list the three assumptions behind "no average drag".
- **Claim 4.** The proof failed for a field with a lump at p = 0. Split the lump off first. A field that is only a random constant is a real exception.
- **2605.05375.** Opened again. Section IV does offer two versions, "either fixing" the vector modes "or setting it free", and the words "infinite diffusion in that region" are about the vector mode. The table now has a row for each.
- **Positive energy.** Added as a way out.
- **Earlier work.** Opened Pearle (quant-ph/9902046, abstract) and 2302.07283 (around eq 26). Both say what the referee says. Added both.
- **verify.py.** One check's name promised more than it tested. Renamed it. No calculation changed. All checks pass.

We disagreed with nothing in the report. Nobody has rechecked the new text.
