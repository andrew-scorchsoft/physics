# Cold read of "A quiet vacuum or a relativistic average" (v1, 27 Dec 2026)

**One AI reader, given only the PDF, on 27 December 2026. Kept as written, apart from file links. It read an early draft, so equation and page numbers may have moved. No specialist has checked it.**

Read from the PDF only. No web, no repo, no linked notes. Code: [cold-read-code](cold-read-code). Sky and pulsar inputs in my code are from memory, and are marked so there.

**Verdict.** I found no counterexample to Theorems 1(a), 2, 3 or Propositions 3 and 4 when the definitions in the text are applied strictly. But three printed statements are false as worded: the last box (and the abstract's last sentence), Theorem 1(b)'s definition of c_T, and the plain-language version of Theorem 1 in the abstract and Table 1. All three can be fixed with words. Several headline numbers can't be reproduced from what's printed.

## 1. What I came away with after one pass
See its first-pass notes (not kept). Three things I had wrong, and the paper's wording was the cause each time:
- I thought Theorem 1 was about the average change that matter makes in the receiver. It isn't (finding 2).
- I thought the last box was about any theory of gravity. Ordinary quantum gravity contradicts it (finding 1).
- I thought a rest frame in the drag also escaped Theorem 3. It doesn't, unless the noise is tied to the record (finding 5).

## 2. Findings, worst first

### 1. The last box is false as printed, and so is the abstract's last sentence (p11, p1)
The box assumes only: causal, isotropic, never stronger than Einstein's, dark vacuum, Newton's law at 1 mm. Take g = 1, which is ordinary perturbative quantum gravity. Every condition holds, the vacuum is dark, and Im g = 0, so nothing is braked. In (17) both sides are zero. The step "the second term is held down by the sky" uses Re g <= sqrt(2f), and that uses the least noise of a *classical record with independent noise*. It also uses Einstein's response for light. Neither condition is in the box. Proposition 4 itself is fine.

Replace the box with:
> **Suppose that gravity is a classical record with independent noise, and that its pull on light is causal, the same in all directions and never stronger than Einstein's. Then a dark vacuum and Newton's law at a millimetre together mean that something slower than light is braked.** It may be only a ripple about a millimetre long. A quantum theory of gravity escapes this, because its vacuum can be dark without a weaker pull.

Replace the abstract's last sentence with:
> For a classical record whose pull is never stronger than Einstein's, a dark vacuum also means that something slower than light is braked.

Also say which v is used in "can't be more than a few per cent". The identity holds for every v, so say "for v close enough to 1".

### 2. Theorem 1 isn't about "what matter changes", but the abstract, Table 1 and (iii) all say that it is (p1, p2, p3)
r is |Tr(a_g a_h L(|psi><O|))|, an *interference* term between "matter" and "no matter". It isn't the change in anything when psi replaces O.

Counterexample to the wording: the agent asks "is species 2 in its vacuum?" If yes, it does nothing. If no, it measures where species 2 is, and puts species 1 in (|0> + |pair there>)/sqrt2. This is linear, completely positive, breaks all entanglement, commutes with shifts and can be made the same at every boost. *Everything* that species 2 changes in species 1 is relativistic, heat included, and the vacuum stays exactly dark. `t1.py` checks a 5-site version: Choi matrix and partial transpose both positive, glow 0, change in <a> non-zero, interference response 0. The theorem survives because r = 0. The abstract's version of (1) doesn't.

This also hides a real limit. It's the paper's own exit "particles already there". Table 2 files that under "exact causality", but Theorem 1 doesn't assume causality, so for Theorem 1 the exit must be "no vacuum-to-pair response".

- Abstract (1): "If an agent can't entangle two kinds of matter, and its response to a superposition of 'matter there' and 'nothing there' has the same non-zero strength, and at most the same extra heat, at every boost, then ..."
- Table 1, row "What must be relativistic", Theorem 1: "the interference response r, which must not be zero, and the extra heat"
- (iii), last line. Replace "This speaks only of what species 2 *changes*. The glow itself, and its noise, may have any frame." with: "Here r is an interference term. It's what a pull linear in the field of species 2 does when species 2 is in a superposition of O and psi. It isn't the change made by replacing O with psi. An agent that first asks whether anything is there, and does nothing if not, has r = 0 and a dark vacuum, however relativistic its effects. The glow itself, and its noise, may have any frame."
- Heading of (iii): "The response looks the same to every observer."

### 3. Theorem 1(b) is false as printed (p4)
c_T is defined by "the change it makes in <a_h>". Read literally, that's Tr[a_h(L(psi psi) - L(OO))], and the model in finding 2 (with one boson in place of a pair) then has c_T != 0 and n_T = 0, against (5). The proof uses Tr[a_h L(|psi><O|)]. With that definition I can rederive (5), including the factor 1/(2E(2 pi)^{d+1}w).

"Every boost and turn that fits" has no meaning here either, since t0 belongs to (iii) and (b) assumes only (i) and (ii).

Replace with:
> By (ii) the interference term Tr[a_h L(|psi><O|)] can be written ∫dmu h*(k) c_T(k;t,Lambda) e^{-ik·x}.

and
> Suppose also that there are a time t0 and a continuous c != 0 such that, whenever gamma t0 <= T, |c_T(k;t,Lambda)| >= |c(Lambda^{-1}k)| for times t that fill at least half of the run.

Define N_T: "the number per unit volume, N_T".

### 4. "What survives" overclaims, and the medium example isn't shown to pass the sky (p1, p10)
**(a) The abstract** says "What survives is finely tuned, or acts through a medium". That covers only filters of a classical record. Section 5 lists drag, flashes and tied noise as other survivors, and section 6 lists a clock that falls with the source, and a separate delay for spin 0. Replace with:
> Among filters of the pull, the two that we found to survive are finely tuned, or act through a medium whose sound is slower than light.

**(b) "With c_s = 0.1 and a = 0.65 nm the glow ... passes the measured sky."** Integrating (9) with (16) over all s and z < 1 (`t9.py`), I get a glow peaking near 30 eV at E^2N of about 1,700 keV/cm2/s/sr. At 0.25 keV it's about 50, at 0.5 keV about 4, and at 1 keV 0.2. Optical, far-ultraviolet and keV light look fine. At 0.25 keV it's several times my remembered extragalactic value (5 to 10), and comparable with the total. So the choice is marginal at best, and the text doesn't say which band was tested. With a = 1 nm the same point is 0.5, which is safe, and Newton's law is then short by 1.0e-5 at 1 mm. Replace with:
> With c_s = 0.1 and a = 1 nm the glow is finite. It peaks in the extreme ultraviolet, and stays below the measured sky in the optical, far-ultraviolet and X-ray bands [refs].

(and 7e-6 becomes 1e-5). Check it against real data first.

**(c)** For the tuned filter, 1e-28 s divided by hbar/(3e4 eV) is 4.6e-9, not "two parts in 10^9". Either write "about five parts in 10^9" or say which stronger pulsar limit was used.

### 5. Table 2 doesn't say which theorem each exit escapes, and one is misleading (p6, p7)
"Relativistic drag" escapes Theorem 2 only. For Theorem 3 I checked a record plus an extra bath with any friction D_b (`t4.py`). If the noise is independent, positivity gives M(D - D_b) >= |F|^2/4, and the glow bound |F| - Im F stands. It fails only if the noise is correlated with the record. So Theorem 3 is right, but Lemma 4's printed proof covers friction only in F itself, not friction that comes with script-D. A reader will spot that hole at once, because section 5 uses exactly such a drag.

- Add to Lemma 4's proof: "If the extra noise brings its own friction D_b, positivity with independent noise needs 4M(script-D - D_b) >= |F|^2. The strength with which the vacuum absorbs P is then M + script-D - D_b - Im F, and the same bound follows."
- Add a column "Escapes": not entangling, 1 and 2 (3 if the record is dropped); linearity, all; pull, all; drag, 2; joint kicks, 2; causality, 2 and 3 (for 1 the exit is r = 0); tied noise, 3.

### 6. "One species at a time" contradicts itself (p5)
"Each Kraus operator acts on one species" and "noise on the two species may be correlated" can't both hold: correlated noise needs Kraus operators such as A1 + A2. The proof uses n + iq, so it needs the wider class. Replace with:
> **No joint kicks.** Each Kraus operator is a sum of terms, each a local operator on one species only, such as A1 + A2 but not A1 A2. So noise on the two species may be correlated.

With that reading, Lemma 3 passed (`t3.py`, 40,000 random generators). About 26,000 passed the PPT test on simple inputs, none broke (7) (largest ratio 0.92) or (8), and the pull came out as h + q.

### 7. "By more than its boost squared" is wrong (p4)
The integrand in (6) is r^2/(1+q). So r need only fall faster than 1/gamma, or q grow faster than gamma^2. Replace with:
> So fast matter must lose its grip on what it pulls faster than 1/gamma, or heat it faster than gamma^2, or some mix of the two.

The Corollary also assumes the rest of (iii) without saying so. Add after "depend on the boost": "with packets and a time t0 as in (iii)".

### 8. Headline numbers rest on inputs that aren't given (p7, p9)
- **No reference or criterion** for "the measured X-ray and gamma-ray sky", which sets every number in section 6. Add both.
- **0.7 MeV.** With (9), pairs up to hbar c/52 um, 100 Mpc and a standard sky fit, I get 1.25 MeV and a boost of 3e8 (`t5.py`). At 0.7 MeV my glow is only 13% of the sky. That's a factor 1.8, so not fatal, but it doesn't reproduce. The *photon* energy where the glow touches the sky is 0.9 MeV, so check that "total pair energies" is meant.
- **5.9e-22 s.** I get 7.0e-22 (`t6.py`), so it's right to about 20%. But it uses 40 um, while section 4 says that Newton's law is confirmed to 52 um. With 52 um mine falls by 26%, so the printed value would be about 4.4e-22, and "six million" becomes about four and a half million. Either cite a test that supports 40 um, or use 52 um throughout.
- **3.9e-21, 1.8e-22, 6e-25, 270, 0.99998 and "half a centimetre"** have no derivation in the paper. I didn't check them.

Replacement for section 4: "... up to total pair energies of about [value] MeV. Here we ask that E^2 dN/dE of the light stays below the fit of [ref] at every photon energy, for pairs made uniformly within 100 Mpc."

### 9. Propositions 1 and 2 are thinner than they look (p8)
- Proposition 2 has no proof, sketch or link, yet the text says that it "settles what joint kicks can do". Add a five-line proof or a link, and write "limits" for "settles".
- "The model shows that this power is sharp." The printed model has d ~ gamma^-4, so heat ~ gamma^4, which isn't sharp. The glow converges for any d ~ gamma^-p with p > 2. Replace with: "and the same model with d ~ gamma^-p, for any p > 2, shows that this power can't be improved."
- "No such model exists" for a massless source is a theorem without a proof. Prove it, link it or cut it.
- The abstract's "a causal model whose cost is hidden in heat" doesn't say that its source is a scalar field, not energy. Write "a first-order toy model, not of gravity, whose cost is hidden in heat".

### 10. (4) isn't proved as printed (p3)
Lemma 2 needs both packets in k_z >= 0. Main-text packets needn't be, and a back-to-back pair never is. For a packet with q_z < 0 the count in Lemma 2 can overshoot by 10^4 (`t2.py`). Appendix A mends (2) with an extra boost, but that changes t0 in (4), and section 8 calls (4) "the claim". Add after (4): "This holds as written if both packets lie in k_z >= 0. If not, an extra boost gamma_0 is needed, and Gamma becomes T/(t0 times a constant set by gamma_0)."

Also for m = 0, (iii) must say "and clear of k = 0", as Lemma 2 does. Keeping clear of a cone doesn't stop <E^-d> from being infinite.

### 11. Theorem 3: "has a 1/P^2 part" isn't defined, and the abstract drops it (p6, p1)
The proof shows that the only exceptions are finite sums of odd powers of sqrt(P^2). Replace with: "If F2 is causal, relativistic, grows no faster than a power, and isn't a finite sum of odd powers of sqrt(P^2) (pure friction), the total rate is infinite". The proof also needs power growth at z = 0, not only at infinity. Add "(other than pure friction)" in the abstract after "average response", and in Table 1.

### 12. The abstract's opening is too strong
"If gravity isn't quantum, it must add noise" fails for semiclassical gravity, as Table 2 says. "Relativistic noise creates particles without limit" is stated in section 1 only for noise without memory. Replace with: "If gravity isn't quantum but still acts linearly on quantum states, it must add noise to matter. Relativistic noise without memory creates particles from empty space without limit."

### 13. Small things
- Conventions: "V_1 = 1" is wrong for the length of [-1,1]. |S^0| = 2 gives 2. Write "for d = 1 take |S^0| = V_1 = 1, since there are no turns".
- Table 1 says that pull and drag are "both causal". Theorem 2 asks only for a relativistic drag. Write "pull (causal) and drag".
- (ii) has a bold title and no statement. Add: "L commutes with shifts, and O is unchanged by them."
- Lemma 1's proof: "because the two modes commute" isn't needed. The step is just the cyclic trace.
- (iii) and "cell" are defined only for pairs, but "Why the two parts differ" uses a single-boson response. Add "(or one packet h, with mu = r^2)".
- D ~ omega^{3/2}(1+k^2)^2 has no units. Write (1 + k^2 l^2)^2.
- "An identity like the one below" (p9): say "like the sum rule in the proof below".
- "Compared 18 models": Table 3 has nine rows. Say how the 18 are grouped.
- "Nor do we claim it for a response that's seen only near the end": good, but the abstract's "respond throughout the run" is the only hint there.
- Appendix D's list of old errors needs context that a reader doesn't have.

**Layout.** Figure 1 and its caption are on different pages. Its bars end at arbitrary points with no arrows, and the two "needed" bars touch, so they look like one range, though the pale one holds only for filters that only delay. A third of page 11 is blank, because Table 3 moved to page 12. (17)'s number falls onto its own line. There's a stray proof box on its own line on p3. "GRAVITY 23 /" on p1 becomes "GRAVITY / 23" elsewhere. Reference 32 splits across pages. Lemma 3 comes before Lemma 2.

## 3. What I checked

| Item | Result |
|---|---|
| Lemma 1 | Derived. No violations in 4,000 random blocks. Bound is reached exactly by P = \|1,1>, Q = \|0,0> |
| mu, (3) | Correct root, to 1e-15 |
| Lemma 2 | Derived for all d. Largest ratio 0.965 for d = 1, m = 1, and 1.000 for a narrow packet at q_z = 0. Holds only for q_z >= 0 |
| Theorem 1(b), (5) | Constant correct with the interference definition. False with the printed one |
| Corollary (6) | Derived, with the unstated assumptions in finding 7 |
| Lemma 3, (7), (8) | Derived, and tested on 40,000 generators |
| Theorem 2 | I can follow it. No counterexample |
| Lemma 4, Theorem 3 | s^2/8pi and Gs derived. Extra friction needs the added line |
| Sum rule, (12) | Correct (0.79999 against 0.8) |
| (14) and -3 | Correct for uniform and Gaussian stars, and -2.999 for an eccentric orbit |
| (15) | 9.5e-29 s. Correct |
| Spin 0 at four times the delay | Correct (4/3 against 1/3) |
| (16) | \|g\| <= 1, real below c_s, causal, 32a/(pi r): all correct. Sky: see finding 4 |
| (17) | Agrees to 9 digits or better for three filters and four speeds |
| Appendix C, one flash | Algebra correct (sum K†K, H, pull, false alarms, heat). The "all flashes" step is a sketch, and I couldn't check it |

## 4. Counterexamples I tried
- **1(a):** ask-first agent. It breaks the wording, not the theorem.
- **1(b):** the same agent breaks it as printed.
- **2:** correlated noise, direct force, strong or negative drag. None works.
- **3:** cold bath with its own drag. Fails if independent, works if tied to the record, as the paper says. Pure friction escapes, as the proof says.
- **Prop. 3:** pure delay e^{i omega T} is excluded by g -> 0.
- **Prop. 4:** holds. g = 1 breaks the box after it.

## 5. What I'd cut, and the one best change
**Cut:** the pion fallback, the "only delays" numbers and the "above 1 m" number (they rest on unprinted proofs and make figure 1 harder to read), the 0.99998 remark, the massless flash claim, and the list of old errors in Appendix D. Section 6 could be its own paper.

**One change that would help most:** after Lemma 1, add a short worked example with one mode on each side. Show what r is, show that it's an interference term, and show the ask-first agent next to it. Then put the conditions of each theorem, in the same words, in the abstract, Table 1 and both boxes. Findings 1, 2, 3 and 5 are all the same fault: a condition that the proof uses is missing from the sentence that people will quote.
