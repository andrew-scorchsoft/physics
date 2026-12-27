# Referee's report: gravity that can't entangle, and the glow of empty space

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** It covers [PROOF.md](PROOF.md), [README.md](README.md), [DEAD-ENDS.md](DEAD-ENDS.md), and step 4 of the [blind report](blind/REPORT.md). I read the setting and the theorem first and looked for a counterexample, then checked the proof, and opened the blind report last. My code is in [referee-code](referee-code) and shares nothing with the other scripts. **Repairs marked [mine] haven't been refereed.**

## 1. Verdicts

| Statement | Verdict |
| --- | --- |
| Equations (1) to (4), the lemma | **STANDS** |
| Section 3, from one kick to a field | **STANDS WITH CHANGES.** Three gaps in the wording, all repairable (section 3) |
| Equation (5) | **STANDS**, but it's weak. A sharp form is one line longer (section 4) |
| Equation (6) | **STANDS**, and it's the true minimum |
| **The main theorem** | **STANDS WITH CHANGES.** Infinite, at lowest order, in this setting. I found no counterexample |
| Section 5.1, particles already there | **STANDS**, for free fields at first order |
| Section 5.2, drag with a frame | **STANDS WITH CHANGES.** It meets every condition listed, but at first order only. Beyond that, w⁵ drag runs away |
| README, "choose one" of three | **FALSE as worded.** There's a fourth way out, which the same page lists as open |
| Blind report, step 4, the inequality | **STANDS. The mathematics is KNOWN.** It needs helper systems, which PROOF.md doesn't assume |
| Blind report, "the receiver must be heated" | **STANDS** |
| Blind report, "infinite for the receiver itself" | **STANDS WITH CHANGES.** Only if the exact response is the same at every boost, and "in the same region" is wrong |

It doesn't meet the project's bar, and the README rightly says so.

## 2. The counterexample hunt

None of these gives a finite glow inside the setting.

| Tried | What happens |
| --- | --- |
| Memory | Everything is done at each frequency. My own time-domain model with memory agrees with (2) and (4) to 0.3% (finite packets) |
| Noise in 1 and 2 tied together | It cancels from (4), whatever its size |
| Drag on the pushed species, D_2, with a frame | It never enters (4) for F_21 |
| Noise with a frame in species 1, relativistic drag | A_1 and G_1 rise together. If G_1 is loud, it glows itself. If it's quiet, G_2 has a floor |
| Spikes in the noise | Allowed, but they don't help. The noise in each patch of momenta still has a floor, the same for every boosted patch |
| A pull that's only a spike in s | Not possible for a causal pull. A 1/(s - a) comes with it |
| Mixing of spin 2 and spin 0, or of directions, by noise with a frame | The vacuum's own strength R is diagonal, by rotations in the pair's rest frame. So each direction can be tested alone. Off-diagonal G never enters |
| F_11 with a relativistic drag but any real part | The real part never enters |
| Interacting matter | Fine if its strength R(s) is smooth over some range of s. This needs saying (section 3) |
| The light cone and long distances, for a 1/P² pull | The proof can be done on one range of s, away from s = 0. Nothing there matters |
| Pull through other operators | Then the pull in (4) is the total pull on the two chosen states. The page says this for drag but not for the pull |

**One thing does escape, and the page half says so.** If noise uses other operators, *their* drag must be relativistic too. A theory whose response to T is relativistic, but with a hidden drag on some other operator that picks a frame, isn't covered. It's section 5.2 in another form.

## 3. Line by line

**The test vector and (3): right.** The input has exactly zero weight on v, not just nearly zero. The packets have momenta near P, well away from zero. So a = ∫ phi·T|0> is exactly at right angles to the vacuum, whatever its shape. Each diagonal entry is a chance, the kicks drop out of the off-diagonal one, and K's one-species parts drop out too.

**K's cross part: right.** Keeping the total chance at one gives (n + ih) T_1 T_2. The order of T_1 and T_2 in time doesn't matter, because they commute.

**Signs and factors in (1), (2), (4), (6): right.** I derived them by hand and checked ten entries in the time domain.

**(4) by another route.** I made 4,000 random steps from local operations and messages, so they can't entangle. Then I used only chances and responses, never n, q, h or K. The rule was reached but never broken. All the kicks used different operators, so this also tests the remark on "noise through other operators".

**Three changes to section 3.**

1. **The expansion fails in infinite space.** If the vacuum glows at any steady rate, the chance that nothing has happened anywhere is zero in infinite volume, however small ε is. So the "o(ε) for single matrix elements" in assumption 2 is never true there. *Repair [mine]:* switch gravity on only inside a large box of space and time. Let ε → 0 first, then let the box grow, then narrow the packets. The packets fade in space as well as time, so nothing else changes. "Can't entangle" must be assumed for the boxed version. Also state the theorem as "no such theory has a finite rate". With an infinite rate, L isn't defined on the vacuum.
2. **"A smooth packet that dies away fast ... works for any field theory" isn't right.** The packet's shape in momentum is phi times R(s). It fades fast only if R is smooth there. New thresholds make kinks, and stable particles make spikes. *Repair [mine]:* ask only that R_1 and R_2 are smooth and positive on *one common range* of s. That's weaker than "every s above s_0", and it's enough. If T has more than one part of the same spin, F is a matrix, so choose one direction in it. Conserved T has only one of each, so it's safe.
3. **F. and M. Riesz is used where its usual form doesn't apply.** F_21 is a measure only over the range of s where pairs are tested, not on the whole line. The local version is a theorem: Berhanu and Hounie ([math/0109056](https://arxiv.org/abs/math/0109056)) prove it for a wider class of equations. Cite that. (Positivity on a patch gives a measure without Bochner's theorem, too.)

**Better: drop both big theorems.** The blind report's step 3 does without them. Take a patch A of momenta where F_21 isn't zero, and boosts of it that don't overlap. In every patch, c² <= G_2 (sqrt(A_1) + sqrt(G_1))², with the same c and the same drag. So G_1 and G_2 can't both fade away. Spikes are allowed. All it needs from analysis is that F_21 can't vanish on a whole range of s, which is elementary. I checked this argument and suggest using it for "infinite". Riesz and Privalov are then needed only for the size in (7).

**The rest is right.** That covers the use of drag in A - G, the use of (5) spin by spin, the rate formula, the boost integral, the cut-off formula and the light figure G_N s. A one-species drag with a frame doesn't save a two-way pull.

## 4. A sharper (5) [mine]

For either sign of the drag,

  **G_1 + G_2 >= sqrt(D_1² + |F_21|²) - D_1.**

*Proof.* Let a = sqrt(A_1) + sqrt(G_1). Then G_1 = a²/4 - D_1 + D_1²/a², and (4) gives G_2 >= |F_21|²/a². So the sum is at least a²/4 + (D_1² + |F_21|²)/a² - D_1. The least value over a is the formula. ∎

It's 2 to 4 times bigger than (5) when D_1 >= 0. A convex programme over all four rules in (2) reaches it to six figures for a one-way pull with D_2 = 0. So nothing better follows from (2) if only F_21 and D_1 are known. Put it in (7).

The same programme gives (6) to 2 parts in 10¹⁰.

## 5. The two counterexamples

**5.1 stands.** S_i|0> = 0 exactly. The noise is a positive function of P² at spacelike P, so the step is completely positive and has no frame. The mixture of product operations is right, term by term. My kick rate is 5.3696, against their 5.3695. The commutator of S(x) with S(y) carries the vacuum correlation W, and so does the commutator of S with an ordinary local field. So a signal really can leak outside the light cone. The tail falls as exp(-mr) times a power of r: at r = 5/m the slope is still 1.3 m, not m. Say that it's shown for *free* massive fields.

**5.2 stands at first order.** The noise is positive, the step is a mixture of product operations, and the drag is a contact term, so the first-order average law is causal. My total converges: for c = 0.01 and pairs above s = 4 m² it's about 123 in their units. One entry in the table is slightly off: 0.441 should be 0.440. Three limits need stating.

- **It isn't stable.** Put a drag ε w⁵ on an oscillator and keep it exactly. It has runaway solutions, growing at about ε^(-1/3)/2. That's the disease of radiation reaction, only worse. A real absorber can't have drag that grows as fast as w² for ever at a fixed wavelength.
- **It doesn't need w⁵ [mine].** Drag that goes as w^(3/2) (1 + k²)² is causal at first order, has no runaway at any k in its own frame, and gives a finite total (about 1,000, for c = 0.01). It carries a long memory. I haven't shown that it stays causal, or stable in a moving frame, once kept exactly. So *whether a sound theory of this kind exists is open*, and the README should say so.
- **For real stress tensors, "D_i = c w⁵" needs care.** Contracting T^ab with T_ab has no fixed sign at spacelike P. Use the frame's own sum of squares instead. Then drag is at least c w⁵ in every direction at timelike P, and G = sqrt(d² + |F|²) - d still works, with d the least drag and |F| the largest size of the pull [mine].

**README.** "Choose one: a rest frame in the average law, a breach of causality, or a glow without limit" leaves out kicks on both species at once. Add it, or add "if each kick acts on one species".

## 6. The blind report

**The two agree.** The blind table is equation (2), and its key inequality is (4) with the species swapped. Its theorem is the main theorem, with the same two exceptions. It got there without seeing the proof. Two differences matter.

- It assumes helper systems, and calls one on the source "essential". **That isn't so for a short step.** Excited inputs do the same job, as PROOF.md shows. PROOF.md has the weaker assumption, so the stronger lemma.
- Its proof of "infinite" is simpler and safer (section 3 above).

**Step 4 is right.** Start species 1 in the vacuum, with a helper beside species 2. If 1 ends up unentangled with the helper, then E* after a transpose is completely positive. The usual Schwarz inequality for that map gives E*(X)E*(X)⁺ <= E*(X⁺X). X is bounded here, momentum conservation removes the self-force term, and n cancels for any X. So the stated bound on making a packet follows.

**It's KNOWN mathematics.** Størmer uses exactly this, for unital maps that are "2-copositive" ([0904.0103](https://arxiv.org/abs/0904.0103), proof of Lemma 5). Mukhamedov and Chruściński call it the co-Kadison-Schwarz condition ([2603.11204](https://arxiv.org/abs/2603.11204)). "The order on the left is what is new" should go. I ran three web searches on 27 December 2026 and found nobody using it for forces. That isn't a full search.

**What it adds.** It's exact. It needs no weak coupling, no list of operators and no word about noise or drag. It says directly that a receiver which answers must sometimes answer when nothing is there.

**What it costs.**

- **It needs the helper.** A plain swap never entangles a product of pure states, leaves the vacuum dark, and breaks the inequality. So it doesn't follow from PROOF.md's assumption 6 at finite times.
- **It's second order in the pull,** where (4) is first order.

**"The receiver must be heated" holds,** exactly by step 4 and at first order by (4): if G_2 = 0 then F_21 = 0. *But "infinite for the receiver alone" doesn't follow at first order.* A loud source can leave the receiver with a finite total. Step 4 gives it only if the exact response, drag and noise included, is the same for every boosted packet. The boosted packets aren't "in the same region" either: they stretch in time. Count packets per unit of space-time instead, which is the same at every boost.

## 7. Would I accept it?

**Not on its own as it stands. Yes, after these repairs, as a regular article in a specialist journal** (Physical Review D, or Classical and Quantum Gravity). It isn't a letter. The lemma is known in substance, and the boost argument is short. What's left is a clean, honest no-go at lowest order, in flat space, for kicks on one species at a time. Merging it with the [glow result](../glow/PROOF.md) would make a stronger paper, as the search report says. The final wording needs a fresh search first.

**Who would act differently?** The few groups who build models that can't entangle: they'd have to say which exit they take, and write down their drag. People who set noise bounds might stop dropping drag. Experimenters wouldn't change anything, and most physicists wouldn't either.

**What would change my mind on the theorem:** a causal pair F_21, D_1 that's relativistic, with G_1 and G_2 both adding up to something finite over boosts. By the patch argument, that would need (4) to fail.

## 8. What I didn't check

- The search report, or whether the papers cited in PROOF.md say what it claims. I opened only the three papers linked above, and read only the parts I quote.
- Kicks on both species at once (5.3), apart from the Reeh-Schlieder remark, which is right.
- Anything beyond first order, except the runaway in section 5.

Code: `lemma.py` (needs numpy and cvxpy) and `examples.py` (numpy and scipy). Output is in `lemma.out` and `examples.out`. Both run in seconds.
