# Recheck of what changed after the referees finished

By a fresh AI agent, 26 December 2026. It wrote none of the work and refereed none of it, and isn't a human specialist. It read the changes to every README.md, PROOF.md, DEAD-ENDS.md and script in this folder, and worked each one out before reading its justification. It changed nothing else.

## Verdict

**The repaired proofs are sound. Several README claims still aren't.** I found no new error in a repaired proof that breaks a theorem. But five README claims, in four folders, are still FALSE as worded because a condition is missing. And one repair now says something stronger than its evidence.

**Fix these first:**

1. **t05-08, claims 3 and 3c.** They need "the average push doesn't depend on where the pair is". Without it, the ħ² limit is FALSE, even for unentangled starts. The last line of Corollary 3.3 in PROOF.md has the same fault. The referee missed this too.
2. **t02-103, reflection symmetry.** "Our change breaks reflection symmetry" is too strong. For labels 2, 3 and 4 the change can very probably be kept *with* reflection symmetry.
3. **t18-103, short answer.** "It's enough if both bidoublet fields are taken positive" is FALSE unless every quartic coupling is positive too.
4. **t02-102, claim 2.** As worded, pure supergravity is a counterexample. Three conditions are missing.
5. **t17-101, the "never three" row.** It leaves out "anomaly-free" and "rank at most two". Without the first it's FALSE.

**The two arguments that only referees had read both hold:** the odd-ball argument in t05-48 (one step needs a line added) and "N is even" in t17-101.

| Folder | Repaired proof | README wording |
| --- | --- | --- |
| t05-08 | Holds, but Corollary 3.3 lacks a condition | **Two claims FALSE as worded**, one more needs a condition |
| t02-103 | Calculations hold. The reading of them is too strong | **Too strong** |
| t18-103 | Holds | **One sentence FALSE as worded** |
| t02-102 | Holds | **One claim FALSE as worded** |
| t17-101 | Holds | **One row FALSE as worded** |
| t05-106 | Holds, with one slip in a remark | Short answer needs two conditions |
| t05-48 | Holds, one step needs a line | Fine |
| t05-107 | Holds | Fine |
| break-t05-34 | Holds | Fine, one small condition |

## t05-08: momentum and classical gravity

**Now correct:** the entangled-start counterexample, Theorem 2's wording, the position-only formula for every starting state, "what survives for every state", the new sentence in Proposition 4, and the LISA Pathfinder figure.

**Still wrong: claims 3 and 3c.** Set ħ = 1.

- Read only x_A, weakly, with back-action at rate k. Push A by +cy and B by -cy, where y is the reading.
- Only local measurements and messages are used. Action equals reaction, and total momentum is conserved on average.
- The total jitters at rate k, and A at rate k + c²/(4k). The product is k² + c²/4. As k falls it tends to **c²/4**, but claim 3 says at least **c²**.
- For claim 3c, B jitters at rate c²/(4k). The product tends to c²/4 as k grows. Claim 3c also says at least c².

Theorem 3 itself is fine. Here the push depends on x_A and not on x_B, so the theorem gives only c²/4. Corollary 3.1 has the missing condition. README claims 3 and 3c don't, and nor does the last line of Corollary 3.3.

*Fix:* add "and the average push depends only on the separation, not on where the pair is". Otherwise use ħ²/4.

**Still incomplete: claim 3b and "A classical field that carries momentum doesn't help".** Theorem 3 holds for a fixed starting state of the field. The README itself says that a field which starts out knowing where the bodies are can push them as Newton's law says and conserve momentum exactly. In that case the total doesn't jitter at all. But the README attaches that condition to claim 1 only ("Claim 1 needs both").

*Fix:* say that claims 3 to 3c also need a field with no prior record of the bodies, or define the gradient at a fixed state of the field.

## t02-103: three quarters of full supersymmetry

**Now correct:** the counts (8, 16, 12 and 6, and 6, 22 and 13), the SU(3) limit, and "if the rule on Z1 holds".

**Too strong: "our change breaks reflection symmetry".** The saved solutions do break it. But the part that breaks it can be moved. I ran two checks in exact arithmetic modulo a prime, using the folder's own functions.

- The five-gluon part of each saved solution (labels 1, 2 and 4) **is** reflection-symmetric, at eight points each.
- In the six-gluon part, the mirror image minus the original isn't zero, but it has no poles. Along six random shifts of the momenta it's a plain polynomial, while each piece alone isn't. So the breaking is only a local six-field term.

Now take labels 2, 3 and 4. There the pattern of legs in Z1 and its mirror image belong to *different* twelve-supercharge amplitudes. So average the sixteen-supercharge part with its mirror. Then give each of the two patterns its own six-field correction, one the mirror of the other. The poles still match, reflection holds, and Z1 still obeys the rule. So the change c(s u (s+u))² survives with reflection symmetry, to first order in c.

*Status:* NUMERICAL, plus the short argument above. **Nobody has checked it**, and I haven't built the full solution.

This doesn't contradict the referee's "0 of 4" for label 4. That run made the sixteen-supercharge part symmetric *on its own*, which is a stronger demand. How a solution splits into that part and the extra terms is a matter of choice.

For label 1, the pattern and its mirror sit in the same amplitude, so my argument fails. That case really is undecided.

*Places to change, if someone confirms this:*

- README: the status line, the short answer, claim 3 and "What it means".
- PROOF.md: "Part B holds only without it" and "With reflection symmetry the question is undecided".
- `scripts/certificate.py` and `scripts/verify.py`: their messages. They test only the sixteen-supercharge part.

*Even if nobody confirms it,* the README contradicts itself. The status line says claim 3 "holds only if reflection symmetry is dropped". Claim 3 says that the case with reflection is "undecided, not disproved". The second is the safe wording.

## t18-103: the vacuum of the left-right model

**Now correct:** the conditions on rho4 and alpha2, the counterexample to the plotted square, the narrower claim 8, and the discussion of eq. (5.4).

**Still wrong:** the short answer says of the four-line rule, "it's enough if both bidoublet fields are taken positive, as that paper does". **FALSE as worded.** The referee's own example has both fields positive, lambda1 = 0.129, lambda3 = -1, and no floor. It becomes true with "and every quartic coupling is positive". The longer README section, PROOF.md and LOG.md all have that condition.

*Small point:* claim 10's FALSE rests, for 2012.13686, on the condition on rho4. Say so there.

## t02-102: eleven-dimensional supergravity

**Now correct:** taking out the graviton pole in four dimensions, the conditions in Theorem B, "the power bound alone isn't enough", and Corollary 2 in PROOF.md.

**Still wrong: README claim 2.** It says that a tree-level theory with 32 supercharges and F → 0 can't have both g0 and g2 constant, and that in D = 11 "no such theory exists". **FALSE as worded.** Pure supergravity at tree level has 32 supercharges, its F goes to zero, and g0 = g2 = 0 everywhere. PROOF.md has the missing conditions: one massless multiplet, a mass gap, and at least one massive state coupled to two gravitons. The README's limits section has the first two, but not the third, which is the one that matters. Row 5 of the referee's table is loose in the same way.

*Small point:* "a forward amplitude bounded by some power of s" should say "with the graviton pole removed".

## t17-101: three families

**Now correct:** the SL(32,C) counterexample (28 x 1 - 28 = 0, and 28 families), the extra line in Theorem 3, shape I in Theorem 8, and the introduction to Theorem 9.

**The referee's "N is even" argument holds.** I rebuilt it. If V has only half-integer spin, every rank-two multiplet has whole-number spin. So all spin-1/2 matter comes from γ net copies of V. Then γ divides N, because the family character has a coefficient of ±1. Anomaly cancellation gives γ = -(α(n-4) + β(n+4) + δn). Every half-integer-spin piece has even dimension, so n is even, and so are γ and N.

**Still incomplete: the README row for it.** It gives no conditions beyond the gauge-boson rule. It needs "rank at most two, anomaly-free, clean", as its neighbours say. (The page's introduction does ask for no anomaly, so this one is easy to miss.) Without anomaly cancellation it's FALSE: let V be a spin-1/2 doublet times three families, and use it once. At higher rank nobody has shown it.

## t05-106: the expanding universe

As asked, I skipped the example on the expanding half. Someone else checked it in [HALF-CHECK.md](t05-106/HALF-CHECK.md). I read only the opening of that report, after reaching the points below.

**Now correct:**

- Claims 1 to 4 as worded in the README, with their conditions.
- The counterexample to claim 2 without the shared symmetry.
- "What Theorem 2 doesn't say". A Gaussian of width w has overlap 1.88 sqrt(w) exp(-w²/2) with the wave, by hand. That gives 1.14 at w = 1 and 0.036 at w = 3, matching the 1.1 and 0.04 quoted.
- The table. I recomputed all three rows, including the lifetimes.

**Still to fix:**

1. **The short answer promises more than the example gives.** The page asks about a gravity that "treats every place, time and direction alike". It then says that on the expanding half "there seems to be a real way out". But the example picks out a place, as claim 6 admits. It breaks claim 1, which doesn't assume a symmetric response. It doesn't show a way out for a gravity with the full symmetry. The short answer should say so.
2. **"No way out" leaves out the escape by infinite decoherence.** The short answer and "What it means" say that a classical gravity with all the symmetries can feel only the trace. The theorem also needs superpositions to have a finite lifetime. The limits section has this, but the headline doesn't.
3. **A slip in the new remark on potentials (PROOF.md, section 3).** It says that C and C\* are neighbouring steps in a chain where each step kills the one before. But section 1 says that C\*C isn't zero. The second step must be C\* *after taking the dual* of the Weyl tensor. The dual can be undone, so both have the same image, and the suggested route survives. The cohomology is right: the third compactly supported group of R x S³ is zero.
4. *Small:* "Each condition is needed as far as we know". Only the need for the symmetry is shown. Say just that.

## t05-48: hidden qubits

**Now correct:** d = 1, the two weights of 1/2 for d > 1, the one-axis argument, the meaning of "couplings", the Bell-pair example, how M is prepared, and "exactly reversible motion".

**The odd-ball argument holds.** I went through it for every odd d ≥ 5. Step 4 for (v + w)/√2 and (v + Jw)/√2 does give g(v)g(w)\* = 0, and that does force T = 0.

**One step needs a line.** Step 1 reads "matching the coupling gives hT = Th = G(n)". That treats the coupling as matched on the density matrices themselves. The claim says only that all *probabilities* match, which is weaker, because the model's effects might not see every part of a matrix.

*Easy fix:* add to the claim "and the image of each evolved state is the evolved image".

*The claim seems to survive without that.* My route, which **nobody has checked**:

1. The total probability gives tr(T exp(-ith)) = cos t, so h² = 1 on the support of T.
2. The perfect effects for ±n give [h, T] = 0 and hT = G(n).
3. Perfect effects at the half turn act only on the off-diagonal part G_o(v), and give G_o(v)² = T².
4. So S(v) = T⁻¹G_o(v) obeys the Clifford relations. Matching the turn J makes i h S(Jv)S(v) equal to 1 on the support of T.
5. Then S(Jv)S(v) = S(Jw)S(w) for w at right angles to n, v and Jv. Four anticommuting matrices can't do that.

README claim 4 doesn't depend on any of this. It's also FALSE through claim 3's example.

## t05-107: jumpy noise

**Everything I checked is correct:**

- *Section 0.* If K is positive definite, so is |K|² (Schur). So only its size need depend on the difference.
- *Section 1 and claim 8.* The fair coin is invariant under the whole of SO(2,1), with no fixed vector. Spin-2 isn't affected.
- *Step 2.* The product theorem is the right one, and step 1 supplies the sigma-finite measure it needs.
- *Step 4.* Covering a larger set by small ones works, because changing basis costs a bounded factor.
- *Step 6.* I redid the change of variables. For fixed U the integral over z uses step 5. The set left over has the same size as {u in O : u⁻¹p' in K}, so "at most |O|" is right.
- *Step 7.* It uses only that upper bound, in all three cases. I listed the planes that have only weight -1, and they match the text.
- *Section 5.* The stabiliser of a spacelike lattice momentum is a lattice in SO_0(2,1), so claim 5 holds for a field fixed entirely by the lattice.
- *README.* The limits on jumps, on memoryless noise and on claim 4 now match PROOF.md and the referee's list.

*Small point in section 6, older than the repair.* It says that if decoherence grows no faster than linearly for some source, the noise has no finite average size. That can fail at the border. Growth like t/(log t)² beats no power above 1, yet the average is finite, and Lemma 2 then applies directly. The clean condition for an escape is "the average size of phi(b) is infinite for some b".

## break-t05-34: an escape in flat space

**Now correct:** the split of the lump at zero momentum, the rewritten part on frame dragging, the Gravity Probe B sums, the caution about positive energy, and the renamed check.

*Small points:*

- The short answer says flatly that "a gyroscope's drift doesn't depend on which way the planet spins". That also needs "nothing travels faster than light" and "the theory forgets how the spin was started". Both appear only under claim 1.

## What I ran

One thread each, with nothing written to the repo.

| Script | Result |
| --- | --- |
| t05-08 `scripts/verify.py` | Passes |
| t05-48 `referee/nogo_check.py` | Violation 2.0 for d = 5, about zero for d = 3, as the report says |
| t05-107 `scripts/verify.py` | Passes, 45 seconds |
| t02-102 `scripts/verify.py` | Passes |
| t18-103 `scripts/verify.py`, `scripts/shortrule.py` | 40 checks pass. `shortrule.py` runs and shows points with no floor |
| break-t05-34 `scripts/verify.py` | Passes, 15 seconds |
| t02-103, two scratch checks of my own | Described above. They aren't saved here |

These scripts test the calculations. They can't catch a missing condition in a sentence, and that's where all the faults were.

## What I didn't check

- The expanding-half example in t05-106, and `scripts/verify.py` there.
- t02-103's `scripts/verify.py` and the referee's long runs. My two checks share the folder's own functions, so they aren't independent code.
- The computer searches in t17-101, and any code there.
- Any paper. I didn't open the sources that the repairs cite, including the new table rows.
- Parts of the proofs that didn't change, beyond what I needed to follow the changes.
- My own additions: the reflection argument in t02-103 and the longer odd-ball route in t05-48. Each needs a fresh reader. The counterexample to t05-08 claims 3 and 3c takes a few lines, but it needs one too.
