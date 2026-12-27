# Referee's report on the parts that changed

**27 December 2026. One AI referee, who wrote none of this work. No specialist has checked it.** It covers the seven changes listed at the end of [PROOF.md](PROOF.md), and what depends on them. My code is in [referee-changes-code](referee-changes-code) and shares nothing with the other folders. Items marked **[mine]** are new here, so nobody has refereed them.

## 1. Verdicts

| Changed part | Verdict |
| --- | --- |
| **Theorem 2's new proof** (section 4) | **STANDS.** I found no way round it. The proof should say one more thing about the two kinds of noise (section 3). |
| Lemma 3, only for linear coupling | **STANDS** |
| The condition on f in equation (3) | **STANDS.** It's needed: with pair spin 0 kept, the bound itself can fail |
| Section 4, "The mean of phi² is at least the integral of \|F\|" | **FALSE.** One sentence. No proof uses it |
| Section 4, weak self-interaction makes spin 0 only | **STANDS WITH CHANGES.** It assumes that the theory still sees only the trace at second order |
| Section 1, item 6: independent noise | **STANDS.** It has a consequence that nobody has written down (section 5) |
| DEAD-ENDS: the floor follows the record's share | **STANDS.** I derived it, and it holds for any number of directions and complex F |
| Section 5, step 5 in one line | **STANDS** |
| Section 5, step 1, states with one quantum left | **STANDS** |
| Corollary 1: "not zero", and growth at z = 0 | **STANDS** |
| Section 3: trace-only pull at order G | **STANDS** |
| Section 6: figures without pair spin 0 | **STANDS.** A third code gives the same table |

(b1) and (b2) can be called refereed, at lowest order, once the changes in section 7 are made.

## 2. Trying to break the theorem

I looked for a causal, relativistic pull, not zero, with uniform Gaussian noise in any frame and independent other noise, and a finite rate. None survived.

| Attempt | What happens |
| --- | --- |
| Pure friction, F0 = 1/Q | Dark at order G. At order G² the floor is the same positive number at every boost |
| Record noise very quiet at high boost, decoherence very loud (or the reverse) | N = M + D is never below \|F\| |
| Use the contact term to cancel the pairs | Works for pair spin 0 only. Section 3 has the numbers |
| Decoherence that acts on something other than the source of the record | Positivity makes the total decoherence at least the amount F²/(4M) that acts on the source. What's left over is a separate bath. Its quanta are extra final states, so it only adds pairs |
| Decoherence whose strength depends on the record | Ties two kicks to one, so it makes pair spin 0 only at this order |
| Mixes tuned so that A = 0 | Glow at order G (step 5) |
| A massive messenger, a contact response | F has a real part at timelike p. Glow at order G |
| Hidden noise tied to the record, with a tie that changes with boost | **Gets round the total pull being relativistic.** Item 6 already excludes it, but read section 5 |

## 3. Theorem 2: does taking out the average survive both kinds of noise?

This was the main worry. The text treats the two noises as if they were separate, and they aren't quite. At spacelike p, the record's quanta f and the decoherence quanta x **overlap**.

**Derivation [mine].** Let matter's coupling to the record have weight j, and to the hidden noise k, on one branch, with j', k' on the other. The record's average is F(k + k')/2. Averaging over the record gives

  exp[-M(j - j')²/2 - D(k - k')²/2 + iF(j - j')(k + k')/2].

The terms that join the branches are M jj' + D kk' + (iF/2)(jk' - kj'). So the chances are lengths of vectors, with

  <f|f> = M, <x|x> = D, and <f|x> = an imaginary number of size F/2.

These are allowed lengths exactly when 4MD >= F², which is Lemma 1. Matter feels B = f + x. The overlaps cancel in <B|B>, so <B|B> = M + D = N.

At fixed kicks, the two-quanta state for a pair in direction n is

  **psi(n) = X(n) B1 B2 + 2m² x1 x2.**

1. The first term depends on n only through a number, and the second doesn't depend on n at all.
2. Taking out the average over n acts on n alone. It doesn't touch the quanta, or how their lengths are measured. So it leaves psi'(n) = X'(n) B1 B2, whatever the overlaps are.
3. By Pythagoras, the total chance is that of the average plus that of psi'. The second is exactly N(p1) N(p2) times the sum of X'², which is at least |F1 F2| times it.

So the two steps do commute. It also works for the matrices in section 5: the subtraction acts on n, and Lemma 4 then acts on the tensor indices at each n.

**A rest frame does no harm.** N may depend on the kicks' directions. But n runs over the sphere at *fixed* p1 and p2, and the counting of final states is uniform in n in the pair's rest frame.

**Nothing else reaches this order [mine].** Every other term at order G² has a single kick on one side, and that makes pair spin 0. Its product with anything of higher spin is zero. So at order G² the pairs with spin above 0 come *only* from two-quanta states. That covers mass shifts, third moments and loops together.

**Checks** (`two_quanta.py`).

- I evolved the second-order mode equation with unequal kicks (energies 2.1 and 0.7, wavenumber 2.6, in units of m). At three directions, two record kicks give X, one of each gives X, and two decoherence kicks give X + 2m², to 0.0001.
- The overlap matrix is positive exactly when the weight of (histories, record) is, in 400 random cases.
- Over 6000 random kicks and noises: without spin 0, the chance is N1 N2 times the sum of X'² to rounding, and never below the floor. **With spin 0 kept, it fell to 0.03 of |F1 F2| times the sum of X².** So the old bound was false, not just badly argued.

**The other steps, by hand.** d1 = p1² + 2w w1 - 2|q| n·k1 is linear in n, and k1 isn't zero for a spacelike kick. d1 d2 = d1(Sigma - d1), with Sigma = d1 + d2 fixed, so 1/d1 + 1/d2 isn't constant. F is analytic at p² > 0, so it's non-zero almost everywhere.

**The boost sum survives.** X' is built from d1 and d2, and the average is over the pair's own rest frame. So the floor depends on s alone. For F = 1/Q² and F = 1/Q, I rebuilt d1 and d2 from boosted four-vectors at three speeds and got the same positive number each time.

**Lemma 3.** Right as now worded. W(p) - W(-p) = -2 Im F fixes the commutator, framed noise or not. A leftover response that vanishes both outside the future cone and outside the past cone sits at one point, so it's a polynomial.

**Weak self-interaction.** "A single scalar kick" is true if matter feels only the trace at second order too. A theory could be trace-only at first order and pick up a traceless part, such as (d_a phi)(d_b phi), at the next. That makes spin 2. The cure is easy: 1/d1 + 1/d2 isn't a polynomial in n, so it has parts of every even spin. Keep pair spin 4 and above, as in section 5, and the proof goes through.

## 4. The false sentence

"The mean of phi² is at least the integral of |F| over all boosts, so it's infinite as well." That mixes up M and N. The mean of phi² is the integral of M alone, and M has no floor of its own. Take M = |F| exp(-k² - w²) and D = |F| exp(k² + w²)/4, in any units. That's allowed, and the integral of M is finite while that of |F| isn't (`shares.py`, part 5). What's infinite is the mean square of the *whole* noise, phi + xi.

Nothing depends on it. Section 3 above shows that mass shifts can't reach the pairs we keep.

## 5. Independent noise, and the share

**Is the remark true?** Yes. Here is a derivation for any number of directions **[mine]**. Let C be the covariance of the hidden noise with the record. Given the record phi, the hidden noise is C M⁻¹(phi - F T), plus a part that's independent of phi with variance S. So matter feels

  K phi + g T + (independent noise), with K = 1 + C M⁻¹ and g = -C M⁻¹ F.

That's Lemma 1's setting again, with a record K phi, response K F, and a direct response g. So, for every v,

  **N >= |v⁺ K F v| + |Im v⁺ g v|.**

- For one direction and real F and c, it's |1 + c/M| |F|, as DEAD-ENDS.md says. It's reached at M = |F|/(2|1 + c/M|).
- A complex tie costs extra, through Im g.
- So the only thing that has a floor is the part of the pull that the record carries.

`shares.py` tests the positivity condition against explicit matrices in 1500 cases, and the floor in a million one-direction cases (least ratio 1.000000) and 20,000 five-direction ones.

**Does item 6 shut out every disguised direct force?** Yes, given item 3. An untied hidden noise makes K = 1. An openly direct force is g, which item 3 already sets aside. At order G it's enough that the other noise is uncorrelated with the record. At order G² it needs more: independence, or ties as weak as those in section 5, step 1. Read "other noise" as xi itself. What matter feels is xi(1 + phi), which isn't independent of phi.

**What this means for the claim [mine].** The share K can depend on the frame. Take K = 1 at the boosts we test, and let it fall to zero at high boost. Let F be Einstein's or Newton's, which is real off the light cone. Then the *total* average pull is relativistic at every boost, positivity holds, and the floor from these proofs can have a finite sum. So the theorem is really this: **the part of the pull that the record carries can't be relativistic.** Without item 6, the frame could sit in *how much of the pull is classical*, and never show in the average. The page should say so. It's a real way out, though at high boost the pull is then a direct force, which could entangle masses.

## 6. The smaller changes

**Step 5.** R_2 = (s - 4m²)²/6 and R_0 = (4m² - bs)²/12 follow from T_ij = 2 q_i q_j - (a s/2) delta_ij, which I derived by hand. Then 2r² R_0 = R_2. So |F0| R_0 = |F2| R_2, the two Im F terms cancel, and the rate is at least 2|F2| R_2 at any phase. `shares.py` agrees to 1 part in 10¹³. One trap: the bound has to be used for each spin *after* averaging over the pair's direction. For a single direction, |v⁺Fv| is |F2 R_2 + F0 R_0|, which is zero here. Averaging removes the terms that mix spin 2 with spin 0, even for framed noise. The text does it the right way ("Theorem 1, summed over spins").

**Step 1.** Right. States with one and two quanta left are orthogonal at every order. Any interference with the lowest-order one-quantum state needs pair spin 0 or 2.

**Corollary 1.** "Not zero" is needed, and fixes the hole. The growth condition as z goes to 0 is right, and only makes the sum finite. Even without it, F2 would contain only odd powers of Q.

**Section 3, trace-only at order G.** Right for any noise with finite second moments. It needs R_0 to be non-zero at that s, which "where such pairs can be made" covers. By the spikes argument, a real part "at some s" means on a set of s with some length.

**Section 6.** My own code (`pions.py`), with my own kick integral. At finite Q the log formula is right to 1 part in 10⁴.

| Amplitude | By 0.3 GeV, eV/cm³ | Budgets passed at, GeV | Excess, powers of ten |
| --- | --- | --- | --- |
| No pair spin 0 | 40 | 0.2720, 0.2708 | 43.2, 38.3, 26.3 |
| Any mix, spin 4 and above | 0.033 | 0.282, 0.276 | 41.9, 37.1, 25.1 |
| Everything. Not a floor | 1.2 x 10⁴ | 0.270, 0.270 | 43.5, 38.6, 26.6 |

Kicks between 52 and 104 micrometres alone give 0.2 eV/cm³ in the first row, which passes both budgets. The boosts are 3.6 x 10¹⁰ and 7.1 x 10¹⁰. All as quoted.

## 7. Exact repairs

1. **Section 4, "What lowest order leaves out".** Replace the first three sentences and "That doesn't touch (3)" with: *"The mean square of the whole noise, phi + xi, is at least the integral of |F| over all boosts, so it's infinite. Any mass shift that this causes has to be absorbed into the particle's mass. It can't touch the pairs we keep: at order G², every term but the two-quanta one has a single kick on one side, and that makes pair spin 0 only."*
2. **Section 4, after "the same for every kind of kick".** Add: *"The two kinds of quanta overlap, so their chances can't simply be added. But the two-quanta state is X(n) B1 B2 + 2m² x1 x2, and its second part doesn't depend on n. Taking out the average over n leaves X'(n) B1 B2, whose length is N(p1) N(p2) X'²."*
3. **Section 4, weak self-interaction.** Add: *"If the theory stops being trace-only at second order, keep pair spin 4 and above instead. X' has such a part, because 1/d1 + 1/d2 isn't a polynomial in n."*
4. **Section 8, and the README's short answer.** Add: *"If other noise may be tied to the record, the total average pull can stay relativistic. Only the share that the record carries has to break relativity."*
5. **DEAD-ENDS.md.** Drop "We've shown it only for one direction and a real F", and point to section 5 here.

Repairs 2 to 5 use arguments marked [mine]. They're short, but they need a reader who isn't me.

## 8. What I didn't check

- Sections 2, 3 and 7 beyond the changed lines, the prior-work claims, and [spin-half](spin-half/README.md).
- Strong non-Gaussian noise, and anything past the lowest order.
- Whether the way out in section 5 fits any published model.

## 9. Code

| Script | What it does | Time |
| --- | --- | --- |
| `two_quanta.py` | Contact terms, overlapping quanta, the floor in three frames | 12 s |
| `shares.py` | Tied noise, step 5, the mean of phi² | 15 s |
| `pions.py` | All three rows of the table in section 6 | 5 s |

Outputs are next to the scripts.
