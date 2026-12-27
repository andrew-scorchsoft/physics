# Final referee's report on the merged write-up

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** It covers [README.md](README.md), [PROOF.md](PROOF.md) and [PRIOR-WORK.md](PRIOR-WORK.md) from beginning to end. I looked for a counterexample before reading the proofs, and read the two earlier reports only after my own pass. My code is in [referee-final-code](referee-final-code) and shares nothing with the other scripts. Repairs marked **[mine]** haven't been refereed.

## 1. Verdicts

| Statement | Verdict |
| --- | --- |
| **The setting**, as the README words it | **STANDS WITH CHANGES. As worded, it lets in a counterexample.** One missing sentence fixes it (section 2) |
| **(a)** Light at order G | **STANDS**, once the setting is fixed. Say "not zero" for F2 |
| Its repairs: spikes, drag, light-cone causality | **STAND** |
| **(b1)** Trace-only pull at order G² | **STANDS WITH CHANGES.** Equation (3) is wrong for noise from decoherence, because of the contact term. A one-line repair saves the theorem and makes it stronger |
| **(b2)** Any mix, at order G² | **STANDS.** I found no hole. Step 5 has a one-line proof |
| **(c)** 0.7 MeV | **STANDS** as a number. **Its stated assumption needs a change:** tests at 52 micrometres don't fix the pull on light |
| **(d)** Pions, and 4 x 10¹⁰ | **STANDS** as an order of magnitude. The figure of 10⁴ eV/cm³ depends on the contact term |
| "At least 25 powers of ten" (README) | **STANDS WITH CHANGES.** It's the number for any mix, but the README pins it on the trace-only pull |
| Published models | **FAIR**, with three changes (section 6) |

**Would I accept it as a short paper?** Yes, after a minor revision. It suits a specialist journal at the level of a regular article in Physical Review D or Classical and Quantum Gravity. It isn't a letter. The main step is short and its ingredients are published. (b2) is the part with real technical content, and it still needs its own literature search. The paper is a no-go for one class of theories, at lowest order. It doesn't meet this project's bar, and the README rightly says so.

## 2. The counterexample hunt

**One attempt got through the README's wording.** Let matter feel phi + chi, where phi is the record and chi is hidden noise that's *correlated* with phi. Take one momentum p and a real response F. Let M and D be the variances of phi and chi, and c their covariance. Then:

- Positivity needs only D - c²/M - F²/(4M) >= 0.
- The noise that acts on matter is N = M + D + 2c, not M + D.
- With c = -M and D = M + F²/(4M), it's allowed, and **N = F²/(4M)**. That goes to zero as M grows.

So the record's average response is Einstein's, the average pull on matter is Einstein's, matter feels the record "noise included", and the vacuum is as dark as you like. `correlated.py` tests positivity against explicit matrices. At F = 1 it finds N = 0.0005, where Lemma 1 claims at least 1.

This isn't a new way out. The hidden noise cancels the record's noise, so the pull really arrives as a direct, coherent force. That's the README's "part of the pull that bypasses the record". But the README says that "noise, memory and decoherence are otherwise free", and that isn't so. PROOF.md hides the assumption in "N = M + D".

The [first report](../rest-frame/REFEREE.md) (A1) noted that such a force must be excluded. The merge dropped its warning.

**Repair.** In README "Setting" and PROOF section 1, item 5, add: *"Any other noise that acts on matter is statistically independent of the record. If it could be correlated with the record, it could cancel the record's noise, and the pull would then be a direct force in disguise."*

**What didn't get through:**

- Contact responses (F a polynomial). They glow at order G.
- Pure friction, such as F2 proportional to 1/Q. Dark at order G for light, but not at order G² with a massive scalar.
- A mix of spins tuned to cancel. Glows at order G (section 4).
- Infinite, patchy or non-Gaussian noise at order G. No help.
- A record of trace only with massless, conformal matter. Dark, and rightly excluded by m > 0.

## 3. Statement (a) and the older repairs

**Lemma 1.** The factor is right. Given independence, there's a direct proof that uses only the vacuum **[mine]**: start in the vacuum, and compare the record's correlation with the vacuum-to-pair coherence, and the chance of a pair. Cauchy-Schwarz gives N M >= |M - iF/2|², so M D >= |F|²/4 for real F. It needs second moments only. So "any noise with finite second moments" is right.

**Drag.** Correct. The cross term from a direct response g has strength |Im g|, and that cancels the best drag can do. The Hermitian part of g costs nothing, which is why the floor covers only the record's part.

**Rate and totals.** I get s²/(8 pi), five equal shares, G s, l² mu⁴ Lam²/(32 pi³) and G mu⁴ Lam³/(48 pi³) by hand.

**Spikes.** Correct. F has a boundary value from one side only, so the local F. and M. Riesz theorem applies on any interval of s > 0. The bound passes from N to F because F depends on s alone.

**No exact 1/Q² part.** Correct, given the stated growth "no faster than a power", which must also hold as z goes to 0. Say so.

**Light-cone causality.** Correct. The squares of momenta with imaginary part inside the light cone fill the plane minus z <= 0. Lemma 3 doesn't need as much as it says. If a direct force is causal in time only, the leftover contact terms are instantaneous forces of matter on itself, and they don't touch (3) at lowest order.

**Change.** F2 = 0 passes "F2 = i|F2|". So a trace-only pull would count as "pure friction". Write "if F2 is causal, relativistic and not zero" in the README and in Corollary 1.

## 4. Statement (b2), checked line by line

| Step | What I did | Result |
| --- | --- | --- |
| 1. Low spins removed | Derived by hand. Kick 1 on its own leg leaves d1 q x V'(p2)/d1, of degree 3. Tested both legs at three curvature couplings | Conserved to about 1 part in 10¹² on both legs |
| 1. Restricting to spin 4 and up | At fixed kicks the pair's spin components are orthogonal, so the chance is the integral over n of the form with X4 | Correct. The bound holds for each n |
| 1. Weak self-interaction | Counted powers, including three kicks against one, and two against one | Correct. A single T(P) has no spin 4 |
| 2. d1 + d2 | By hand: it's -2 p1·p2 = p1² + p2² + s | Correct |
| 2. The double pole | Contour integral in complex direction, random strengths and curvature couplings | A(p1²) A(p2²) to about 1 part in 10¹⁴ |
| 2. Rational in n | d_i are linear in n, V is quadratic, and the subtracted part is a cubic with constants fixed by the kicks | Correct |
| 3. A not zero | A is analytic, and a rational function on the sphere vanishes only on a thin set | Correct |
| 4. Tuned case | F0 = -2 r² F2 at timelike momentum | Correct |
| 5. First-order rate | See below | Correct, and there's a shorter proof |

I also minimised the size of t over all real mixes at each kick, free and different at the two kicks. It was never zero in 25 settings. The least was 2 x 10^-6 of the largest, so this is weaker evidence than `mix.py`'s suggests. The proof doesn't need it.

**A shorter step 5 [mine].** The strengths are R_2 = (s - 4m²)²/6 and R_0 = (4m² - bs)²/12, times the same phase space. So with F0 = -2 r² F2, you get 2 r² R_0 = R_2 exactly, and F2 R_2 + F0 R_0 = 0. That's just A = 0 carried to timelike momentum. The two Im F terms cancel, and

  **rate >= |F2| R_2 + |F0| R_0 = 2 |F2| R_2, at every phase of F.**

F2 isn't zero almost everywhere, so the boost sum is infinite. No argument about opposite phases is needed. The proof still needs the sharper form of (2), as the note says. `small_checks.py` agrees.

**Wording to fix, no effect on the result.**

- "One quantum can't make spin 4." With framed noise this holds only at lowest order, because a loop of framed noise can add spin. The proof needs only that states with one and two quanta left are orthogonal. Say that.
- Say that X4's strengths are summed over n at fixed p1 and p2.
- The label "PROVED, at lowest order" is honest.

## 5. Statements (b1), (c) and (d)

**(b1): the contact term.** Lemma 3 says that N and F contain everything. That's true for a force linear in the noise. Section 4's coupling is (1 + phi)², and there it fails. The record's noise enters as (1 + phi)². Noise from decoherence enters as xi T[phi], and

  (1 + phi)² + 2 xi (1 + phi) = (1 + phi + xi)² - xi².

So two decoherence kicks make pairs with X + 2m², not X. Evolving a mode directly shows the difference. (The kicks there have no wavenumber, which is enough to test a contact term.) The ratio of the two amplitudes is 0.582 in one case, against 0.578 expected for long pulses. Equation (3) with N = M + D and one X is therefore wrong for (b1). The earlier referee's mode check had record noise only.

**Repair [mine].** Do what section 5 does. Every contact term has pair spin 0, and so does gravity's weak self-interaction in a trace-only theory. Replace X by X minus its average over n. It's still not constant, because 1/d1 + 1/d2 = (d1 + d2)/(d1 d2), and d1 depends on n. The proof then goes through, and it also covers weak self-interaction, which section 4 now says it can't.

**(b1) is often not needed.** Theorem 1 with spin 0 already covers a trace-only pull that's Newton's, or any real F0, at some s > 4m². It holds for any noise, at order G. (b1) matters when F0 is pure friction, or when you only trust the static range, as in (d). Say so.

**(c).** My code gives 0.705 MeV, 22 MeV, 5.1 GeV and 78 GeV, and 1.36 MeV for a sky ten times brighter. For pairs cut at 100 Mpc I get 69 metres. All agree. I didn't redo the absorption or refraction rows.

*Change.* The README says that Einstein's law is "tested for static fields down to 52 micrometres". That test is of the pull between masses, which fixes only (4/3) f2 - (1/3) f0. Light feels f2 alone, and no test at 52 micrometres fixes that. DEAD-ENDS.md already says that the tests see a mix. So (c) makes two leaps, from masses to light and from static to changing. The README admits only the second.

**(d).** By energy, my numbers are:

| Amplitude used | Made by 0.3 GeV, eV/cm³ | Budgets passed at | Excess in powers of ten (age, 100 Mpc, 10 kpc) |
| --- | --- | --- | --- |
| Full X | 1 x 10⁴ | 0.270 GeV | 43.5, 38.6, 26.6 |
| Contact terms removed | 4 x 10¹ | 0.271 to 0.272 GeV | 43.2, 38.3, 26.3 |
| Worst mix, spin 4 and up | 3 x 10^-2 | 0.276 to 0.282 GeV | 42.0, 37.1, 25.1 |

- The conclusion and the boost of 4 x 10¹⁰ hold in every row.
- **10⁴ eV/cm³ isn't a floor.** Near threshold it's nearly all spin 0, which depends on how decoherence couples. Quote about 40 as the safe figure.
- "At least 25 powers of ten" is the last row. The trace-only pull gives 26. And the way out that it closes, "tens of metres", is about the spin-2 pull on light, which a trace-only pull doesn't have. **Repair the README bullet:** "At order G² that way out closes for any mix with Newton's static pull, treating pions as points."

## 6. Published models, papers opened

**[2605.05375v2](https://arxiv.org/abs/2605.05375).** The quotes are accurate. I agree that repair (a) keeps Einstein's average, because the noise matrix can be inverted and the action is least on the averaged equations. Two changes:

- Repair (a) is memoryless, and in this paper noise comes with memoryless decoherence. So its vacuum should already heat at first order, as PRIOR-WORK.md says of the Nordström model. What the theorem adds is that no other choice of noise helps. Say it for both models.
- For repair (b), add that Theorem 1 uses the average only at timelike momentum. The paper describes fixing or freeing the excluded modes in one sector, so the average there may not be Einstein's at spacelike momentum. That doesn't affect the verdict.

**[2401.05514](https://arxiv.org/abs/2401.05514).** The quotes are accurate. One change: the condition "if its matter has a massive scalar" is stricter than needed. Its average is Newton's at every momentum, so Theorem 1 with spin 0 applies at order G to any matter that makes pairs through the trace, for any noise. Quote that first and Theorem 2 second.

I checked one quote from [2611.17642](https://arxiv.org/abs/2611.17642) and it's accurate. I didn't open the other papers, Caponi's included.

## 7. Does the README claim more than PROOF.md proves?

Apart from the changes above, no. Two smaller points:

- "No experiment has tested the average pull at these boosts" has no source. Limits from very energetic cosmic rays losing energy to gravity may bear on it. I haven't checked. Search, or write "we know of no".
- "Refereed before the merge" is true, but the README doesn't say that the repairs were unread then. They've now been read, here.

## 8. Where I disagree with the earlier reports

- **[REFEREE-GAP.md](REFEREE-GAP.md):** its proof is right. It didn't notice that its step 6 collapses to one line.
- **[rest-frame/REFEREE.md](../rest-frame/REFEREE.md), B3:** "The contact term is there and correct" holds for the record's noise only.
- The same report says that assumption 3 excludes correlated forces. It should, but the merged text doesn't say so.

## 9. Exact repairs, in order of importance

1. Setting: other noise is independent of the record (section 2).
2. Section 4: remove pair spin 0, and correct Lemma 3 and equation (3) for non-linear coupling (section 5).
3. (c): say that masses, not light, were tested at 52 micrometres.
4. README bullet on "at least 25 powers of ten", and 10⁴ eV/cm³.
5. (a): "not zero", and the growth condition at z = 0.
6. Step 5: use the one-line version.
7. PRIOR-WORK.md: three changes in section 6.
8. Search the literature for (b2) before calling it ours.

Repairs 2 and 6 are mine. If they go into the proof, someone else should read them.

## 10. Code

| Script | What it does | Time |
| --- | --- | --- |
| `correlated.py` | The hole in the setting | 1 s |
| `spin4.py` | Section 5: conservation, the pole, all mixes | 15 s |
| `headline.py` | 0.7 MeV, 69 metres, pions | 15 s |
| `small_checks.py` | The contact term, and the shorter step 5 | 5 s |

Outputs are next to the scripts. I also reran all seven scripts in `scripts/`, and they give the numbers quoted.
