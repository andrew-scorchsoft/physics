# Referee report on T17-01

*26 December 2026. A second AI agent, which did not do the original work, tried to break it. No human specialist has checked this.*

## Verdict

**The main theorem holds. Four sentences around it say more than was proved, and one credit is missing.**

- **Holds:** if the only unpaired matter is N ≠ 0 standard families, then p + q = 14 and the vector is (2,2) + 10. I reached this by a separate route before opening the proof, then checked the author's proof line by line. I found no gap in Lemma 1, Theorem 1, Theorem 2 or Corollary 2.
- **Holds:** the original wording is false. My own code gives 3 for SO(7,15) and 5 for SO(3,19).
- **False as written:** Theorem 3 ("for any subgroup"), and Corollary 1 ("one irreducible multiplet of any kind"). Both have short repairs.
- **Needs rewording:** "each irreducible multiplet has N = ±1".
- **Not new:** "SO(1,13) only gives an even number of families" is in Nesti and Percacci's 2009 summary.

## What I tried before reading the proof

Scripts are in `scripts/referee/`. They import nothing from the author. Each runs in about a second.

| Attack | Result |
| --- | --- |
| Rebuild the family from a particle table, and the spinor excess as a product over weights | 4 + 10 gives exactly one family and nothing else |
| SO(7,15) and SO(3,19) | 3 and 5 spin-1/2 families, both with other unpaired spins left over |
| Every neutral extra piece up to SO(30) | Only the 4 + 10 case is clean |
| Other irreducible matter of so(14): the 832, the 4928 and a tensor | Excess divided by the 64's isn't constant, so none is clean on the 4 + 10 embedding |
| Fractional weights: replace a weight y by y/k, which still divides the family formula | Fails, because the weights of real SU(2), SU(3) and Lorentz representations are whole numbers. The proof covers this in "The embedding" |
| Cancellation between multiplets, so that the excess starts at a higher degree than n/2 | Harmless. It could only allow n < 14, and the rank step rules that out |
| Reality of the 64 from explicit gamma matrices | Real for (3,11) and (7,7), quaternionic for (1,13) and (5,9), as claimed |
| Finite subgroups | **Breaks Theorem 3** |
| Reducible matter whose parts aren't clean one by one | **Breaks "each irreducible multiplet"** |
| Non-compact hypercharge | Outside the theorem, which requires K compact. The proof really uses that |

My own route: the excess of spinor-type or tensor-type matter is a product over the weights of the vector times a virtual character. Both sides are Laurent polynomials, so factors can be matched one line at a time. The author instead counts degrees and then matches linear factors. The two agree.

## Required fixes

**1. "Each irreducible multiplet has N = ±1" (headline and README table).** Two problems.

- *Scope.* Theorem 1(3) proves it for one irreducible multiplet that is clean on its own. Clean matter made of several multiplets can contain ones that aren't. The reason: characters of so(15) form a ring with 7 independent generators, but the subgroup H has rank 6, so some non-zero combinations vanish on H. Add such a combination to a 64, and choose signs by swapping a multiplet for its dual. The total is still clean, but by Theorem 1 its extra irreducible parts are not. These examples are probably huge and of no use for models. They do make the sentence false.
- *Counting.* N counts the (2,1) part of a complex representation. The number of left-handed families in an actual field is ±1 or ±2, and is always ±2 for Spin(1,13) and Spin(5,9). The README explains this below the table. The claim itself should say it.

*Suggested wording:* "If the unpaired matter is N ≠ 0 families and nothing else, then p + q = 14 and the vector is 4 + 10. A single irreducible multiplet with that property is a half-spinor. It holds one family if it is real and two if it is complex or quaternionic."

**2. Corollary 1 is missing the word "clean".** It says "one irreducible multiplet of any kind holds at most two net families, never three". The table in section 7 has a real irreducible half-spinor of SO(3,19) with five. Add "with clean chirality".

**3. Theorem 3 is false for finite and other disconnected subgroups.** It says "let H be any group mapping to Spin(2m) in any way". The proof uses weights, so it needs H connected. Counterexamples from `scripts/referee/wording.py`:

- The centre of Spin(14) is Z₄. On it, S+ - S- is 64 copies of one character minus 64 of another.
- In Spin(18), take Spin(10) times the Z₃ that turns four planes of the remaining eight by a third of a turn each. The unpaired part is exactly 3 times a non-zero combination.

*Repair:* "connected H", or "any H whose identity component already has a non-zero excess". In the second case, a common factor for H would restrict to one for the identity component. The README line "for any subgroup and any idea of what a family is" needs the same change. Theorem 1 doesn't use Theorem 3, so it isn't affected.

**4. Credit Nesti and Percacci for "even only".** The README lists "'even only' for SO(1,13)" under "What we add". Their summary (0909.4537, section IV) says SO(3,11) "can accommodate three families, whereas SO(1,13) leads to an even number of families". What is new is the proof for every representation and embedding, and the Spin(5,9) case.

## Smaller points

- `verify.py` and `scan.py` print "spin-1/2-only counts" of -2 for so(18), and -20 and -2 for so(26). There the (1,2) part has the *same* sign as the (2,1) part, so the actual net number of left-handed families is zero. The SO(22) and SO(30) cases do have opposite signs and are genuine. Label the difference, or a reader will think SO(18) gives two families.
- The README says Wilczek and Zee's 1982 paper wasn't opened. A course page at LMU Munich has a scan, which I opened. It says a spinor of SO(2n+2m) "decomposes into an equal number of S+ and S-" under SO(2n) and calls this an "incontrovertible group-theoretic fact". It also says SO(14) can't hold more than two V-A families. So mirrors for the *standard* embedding are 1982 knowledge. The README should say so.
- For SO(1,17), the README's "in fairness" line says an unbroken extra group can keep mirrors apart from families. True in general, but not for the U(1) in equation (115): 16bar(1) is the exact conjugate of 16(-1), so that charge doesn't forbid the mass.
- "Not covered: complex groups" deserves more weight. A 2025 paper (2510.11674) builds a gravity-plus-forces model on SO(1,9,C). See the note below.
- `scan.py` stops with an error if run without arguments. The README gives the right command.

## The proof, step by step

| Step | Finding |
| --- | --- |
| Lemma 1 | Correct. For spinor-type matter it is Koike's formula in the proof of his Theorem 2.1. The tensor-type version is on the same page with Sp(2n) characters, so both halves are known |
| Y = ±X | Correct. It needs the vector to be equivalent to its complex conjugate, which holds for SO(p,q) and SO*(2m) |
| Rank gives n ≥ 14 | Correct. Each factor of H acts on the excess, so none can be lost |
| Degree gives n ≤ 14 | Correct. The fifth-power sum is 4,320; I recomputed it by hand |
| Weights fix 4 + 10 | Correct, including the awkward c = 2 colour case |
| Irreducible matter is a half-spinor | Correct. A constant character on H means H acts trivially, and a simple algebra has no other proper kernel |
| Real forms | Correct |
| Corollary 2, even numbers | Correct. The spinor-type and tensor-type parts must be separated first, and the author does that |
| Theorem 2, E6 | Correct. H has the full rank 6, and the roots orthogonal to an SU(3) leave room for two SU(2)s, not three |
| The 231 of SL(22,C) | Correct: 3 net families, everything else self-dual |

`verify.py` passes in 11 seconds, `reproduce.py` passes, and `scan.py su5 30` finds only the 4 + 10 case.

## Quotations checked against the sources

I opened each paper as a PDF.

| Source | Finding |
| --- | --- |
| Agrawal, Nee and Reig, 2611.24671, S3 | Quoted correctly. It has the fifth-degree argument and doesn't discuss the Lorentz group. The author's KNOWN label for the no-gravity version is right |
| Fonseca, 1504.03695, section 3.5 | Correct. The Table 2 numbers match, and footnote 2's "difficult" is there |
| Nesti and Percacci, 0909.4537 | "Largest" is quoted correctly. The "even number of families" sentence was missed |
| Stefas and Zoupanos, 2609.29590, section 5.2 | Correct. I read equation (115) as an image: 16bar_L(1) and 16_L(-1) are both there |
| 2608.23220, equations (28) and (29) | Correct, also read as an image |
| 2309.15892, section 3 | "An additional discrete symmetry" is there |
| Koike, math/0502397, section 2 | Correct |
| Distler and Garibaldi, 0905.2658 | Fairly summarised, but I only searched the text and didn't re-read the proofs |

## Closest earlier work

1. **Agrawal, Nee and Reig (18 November 2026).** Same method, one step short. Restricted to the Standard Model alone, their argument shows only that left and right excesses must be opposite. It doesn't give 14.
2. **Nesti and Percacci (2009).** They have the four groups, one or two families, "largest group" and "even number". They don't treat general embeddings or general matter.
3. **Krasnov and Percacci's review, 1712.03061.** It repeats the real and quaternionic counting for SO(3,11), SO(1,13) and SO(7,7). No theorem.
4. **Wilczek and Zee (1982); Babu, Barr and Kyae, hep-ph/0202178; BenTov and Zee, 1505.04312.** Mirror families for standard embeddings, and possible ways to hide them.

I searched for the theorem in terms of special embeddings, fifth-order indices, mirror families, gravity unification and recent 2026 papers. I also read the titles of the 67 papers INSPIRE lists as citing Nesti and Percacci, and the 29 citing Fonseca. I found no earlier statement of the 14-dimensional result. That doesn't prove there isn't one. INSPIRE listed no citations yet for 2611.24671. I didn't check papers behind paywalls.

**How new is it?** A modest step beyond 2611.24671 in method. The statement with gravity looks new, and it is useful because it covers every embedding.

## A note on complex groups (SKETCH, not a checked proof)

The gap "SO(n,C) regarded as a real group" can probably be partly closed. The complexified algebra is so(n) + so(n), with vectors V₁ and V₂. The excess of any matter lies in the ideal generated by E(V₁) and E(V₂). Suppose X and Y are both whole numbers of families. On the compact group K, V₁ and V₂ agree, so the no-gravity argument forces Y = -X unless n = 10 and V₁ is the usual 10. In that case Lorentz has no room.

For n = 10 the only other option is V₁ = 6 + (weak doublet) x (Lorentz doublet). Then every character has SU(4) symmetry, and a clean Standard Model family hasn't. So SO(10,C) looks impossible too. For n = 14 the leading terms are a *sum* of two products, so the author's unique-factorisation step doesn't carry over. That is a real open case, and I have added it to `proposals.jsonl`.

*In fairness* to 2510.11674: that paper doesn't claim three families, and this sketch assumes nothing is left unpaired. A broken phase that changes the count would change this view.
