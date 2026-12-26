# Referee report on T02-103

Checked on 26 December 2026 by a separate agent with no part in the work. It attacked the claims with its own code before opening this folder. No human specialist has checked it.

## Verdict: holds with changes

- **Claim 1 (Tr D⁴F⁴) holds.** A separate program gives 2/5 and 1/10 for every label dropped.
- **Claim 2 (Tr D¹²F⁴) doesn't hold as written.** The README assumes reflection symmetry, but none of the three saved solutions has it. When I impose it and keep the author's type of terms, the new freedom disappears. The claim stands only with reflection symmetry dropped.
- **Claim 3 is right about the five numbers.** The "8" and "6" need qualifying.
- **Claim 4 holds**, and only under the rule on Z1.
- **SU(3) R-symmetry matters.** Without it, claim 1 fails if the rule is imposed on the one amplitude Z1 only.

## Attack made before opening the folder

I wrote my own six-point test (`referee/ref6.py`, `stage1.py`, `stage2.py`, `stage3.py`; prime 2147483629). It differs from the author's in these ways.

- The superamplitude is a symmetric cubic form on a two-dimensional space, and locality means that form has no unwanted poles.
- Gluon exchange is written with explicit gauge-invariant terms.
- Five-point amplitudes are never put in. They are found by asking that every way of splitting a leg, every flavour and all five rotations give one function.
- The two helicity types of five-point term are kept separate, and reflection isn't assumed.

How the attack ended:

| Check | Result |
|---|---|
| Double-pole numbers left free | came out equal to the four-point numbers |
| Five-field terms | 0, 0, 16 at orders K = 0, 1, 2; the 16 agree with a pencil count |
| Six-field terms, one leg pattern | 0, 0, 6 |
| Levi-Civita terms allowed | no relation on the four-gluon numbers |
| Rule on Z1, any label dropped | a20 = a02 = (2/5) a00², a21 = (1/10) a00², with g = 1 |

The numbers 2/5 and 1/10 weren't put in. The open string therefore passes, and anything with other ratios fails.

My code had two faults that I had to fix. It evaluated 0/0 as 0 at some collinear points, and it had one overall sign wrong in the collinear residue. Each made the ordinary F⁴ theory impossible, so neither could be missed. I fixed that sign by requiring the F⁴ theory to exist.

## Claim by claim

**1. Tr D⁴F⁴ relations. Holds. NUMERICAL.** Checked with my own code. It also confirms the README's claim 2 on alternating helicities: dropping label 1 fixes nothing there, label 4 fixes one combination, and labels 2 and 3 fix both numbers. Reflection symmetry isn't needed. Adding it changes nothing (`refl.py`).

**2. Freedom at Tr D¹²F⁴. Holds only if reworded. NUMERICAL.**

- *What is right.* With my own tests (`claim2.py`), all three saved solutions obey the sixteen-supercharge identity at generic points and with opposite legs collinear. Their residues on both three-particle poles equal products of four-point amplitudes. Their two-particle residue gives one five-point function for every splitting and rotation. The added terms have twelve supercharges, and the total Z1 has no Levi-Civita part. I also confirmed that [14], [25], [36] and their angle partners are the only two-leg collinear points where the six images lose rank.
- *What is wrong.* The README's "Exact claims" list reflection symmetry as an assumption "for all of them". No script imposes it. `claim2c.py` shows that all three saved solutions break it. For label 1, the mirror image of Z1 sits in the same superamplitude, and there the Levi-Civita term doesn't cancel (`claim2b.py`). Averaging a solution with its mirror image doesn't help, because the average then breaks the rule on Z1.
- *With reflection imposed* (`mirror6.py`), the author's type of terms leaves **0 of 4** numbers free, for label 1 and for label 4 (label 4 with two sets of random points). At K = 3 and K = 5 the same program keeps the one free number that string theory needs, for labels 1 and 4. With reflection switched off, it finds the author's direction again at K = 6 (label 4: 1 of 4 numbers free, a62 : a63 = 1 : 2). My first K = 6 runs had too few equations and showed all four numbers free. I discarded them and re-ran with a surplus of equations.
- *Still open.* This doesn't prove that reflection forbids the change. Five-field terms, terms on fields with spin, and different functions for the two helicity orderings were left out, by the author and by me. So with reflection symmetry the question is **undecided**. `mirror6.py` uses the author's basis functions and elimination code. Its identities and mirror terms are mine.
- *Sixteen supercharges allow no free number here* is **KNOWN**: arXiv 2601.11705 section 1.1 reports all numbers fixed "up to and including k=7", apart from a00 and the a(2m-1,0).
- *"To first order in c"* is accurate, and says nothing about a real theory. At this energy order and six particles, c can only appear linearly. Products such as c × a00 first appear at Tr D¹⁶F⁴. Nobody has tested those, unitarity or high-energy behaviour with c non-zero.

**3. Counting without the rule. Holds if reworded. NUMERICAL.** Five free four-gluon numbers instead of two is right. The other two numbers depend on conventions the README doesn't state.

- *Five-field terms.* The "8" ties the two helicity types together with equal coefficients, and doesn't use reflection. I find 16 untied, 12 with reflection, 8 tied, and **6 tied with reflection**, which is the stated assumption.
- *Six-field terms.* The "6" is for one pattern of tagged legs. All patterns together give 22, or 13 with reflection (`sixcount.py`).

**4. The two non-string examples. Holds with the rule on Z1 stated. NUMERICAL**, since it rests on claim 1. The arithmetic is elementary. The infinite-spin example has a21 = a20, not a20/4. For an average of two strings, g² a20 = (2/5) a00² would need the average of α'⁴ to equal the square of the average of α'², so the tensions would have to match. Both exclusions with sixteen supercharges are already in 2601.11705 (its section on ruled-out amplitudes, and its conclusions). What is added is that twelve are enough.

**README claims 4 and 5** (Tr D⁶F⁴, D⁸F⁴, D¹⁰F⁴): not checked with separate code. I only re-ran the author's restricted program, with my changes, at K = 3, 4 and 5. It agrees.

## Does SU(3) R-symmetry matter?

Yes. `nosu3.py` takes all twelve supercharges acting on six scalars without requiring SU(3). There are then 93 neutral terms in place of 6. They can cancel the Levi-Civita part of Z1 for **any** a20, a21 and a00². So with the rule on the literal Z1 only, claim 1 is **FALSE** without SU(3).

If the rule is also imposed on the six relabelled copies of Z1, the published ratios come back in this restricted test. That test uses equal functions for the two helicity orderings and six-scalar terms only.

## Faults to fix

1. `README.md`, "Exact claims", opening line: reflection symmetry isn't used by any script. Remove it for claims 1 to 5, and say claim 3 there **fails to be shown** with it.
2. `README.md`, claim 3 and "The short answer", second bullet: add "without reflection symmetry". Add that with reflection the same type of terms frees nothing, and that the full question is open.
3. `README.md`, claim 7, and `PROOF.md`, "Why we trust that nothing is missing or extra": say that 8 ties the two helicities and ignores reflection, and that 6 is per leg pattern.
4. `README.md`, "Limits", SU(3) item: "we haven't tested that" can now say that claim 1 fails without SU(3) if only Z1 obeys the rule.
5. `README.md`, "What it means": "one of those fails at Tr D¹²F⁴ with twelve" needs the same reflection caveat.
6. `README.md`, the consequence of claim 1: add "if the rule on Z1 holds", and credit 2601.11705 for the sixteen-supercharge exclusions.
7. `PROOF.md`, Part A, "Reflection maps L=2 to L=3": fine as a relabelling of the problem, but it isn't a constraint on each solution. Say so.
8. `scripts/certificate.py`: add a reflection test, so this can't be missed again.

`scripts/verify.py` passes as described. It just doesn't test reflection.

## Earlier work

Searched on 26 December 2026: two web searches on twelve supercharges, N=3 and six-point constraints; an arXiv query on N=3 higher-derivative Yang-Mills; and the INSPIRE lists of papers citing 2601.11705 (35) and 2610.02124 (12). We found no earlier example of claims 1 to 3 for twelve supercharges. An empty search doesn't prove there isn't one.

- [2601.11705](https://arxiv.org/abs/2601.11705), source opened: the sixteen-supercharge relations, the rule on Z1, and both exclusions. It says N=4 is "significantly more restrictive than N=1 or N=2 SUSY" and doesn't treat N=3.
- [2610.02124](https://arxiv.org/abs/2610.02124), searched for its remarks on less supersymmetry: the README's quotation is right. It calls this future work.
- [2612.39162](https://arxiv.org/abs/2612.39162), abstract and introduction read, not cited in the README: asks whether uniqueness "extends to theories with less supersymmetry". Its case is gauge theory with gravity and N=4 in four dimensions, not twelve supercharges. Worth citing.
- 2612.00152, 2609.29919, 2609.25025, 2610.10712 and 2612.35453: word search of the sources only. No mention of N=3 or twelve supercharges.

## Not checked

- The complete problem at Tr D¹²F⁴, with every kind of twelve-supercharge term and reflection imposed.
- Label 2 at Tr D¹²F⁴ with reflection imposed. Only labels 1 and 4 were run.
- Seven or more particles.
- Whether a relation that holds modulo primes could fail over the rationals. My prime is a third one, which makes this less likely still.
- The other papers in the README's list, beyond those above.
