# Is three quarters of the supersymmetry enough to force the open string?

*Idea T02-103, 26 December 2026. One AI agent did the work. A second AI agent [refereed it](REFEREE.md) line by line and rebuilt the main test with its own code. Claim 1 held. Claim 3 is shown only without reflection symmetry, which the first version got wrong. With it, the question is undecided. After that we corrected the claims, the counts and the credits, and added a reflection test to the checking script. No fresh referee has read the corrected text. **No specialist has checked any of this.***

## The short answer

**Yes for the first number we asked about. Further up in energy, we don't know.** In theories of gluons (the particles behind the strong force), full supersymmetry plus one rule about six-particle collisions fixes much of how four gluons scatter. The answer is string theory's. [Half the supersymmetry](../../wave-1/t02-05/README.md) fixes nothing. We tested three quarters, which is twelve supercharges:

- The first number that string theory fixes this way comes out **exactly as with full supersymmetry**.
- Four steps further up in energy, we found a change to four-gluon scattering that full supersymmetry forbids and three quarters allows. **But the solutions we found break reflection symmetry**, the rule that reading the gluons in the opposite order gives the same answer up to a sign. String theory obeys that rule. We don't yet know whether the change survives when that rule is imposed. One simple search says no in the two cases tested. A [later check](../RECHECK.md) argues that it probably does survive in three of the four cases, but nobody has confirmed that.

So three quarters is far stronger than half. Whether it does everything full supersymmetry does isn't settled. This is a computer calculation about an idealised theory, not a proof, and not a sign that string theory describes our world.

## Exact claims

Assumptions for all of them: planar tree level, four dimensions, N=4 particles and two-derivative theory, SU(3) R-symmetry, and, except where claim 7 lifts it, no Levi-Civita term in the six-scalar amplitude Z1 (arXiv 2601.11705 eq. (1.8)). We call that last one "the rule on Z1". **Reflection symmetry isn't assumed.** An earlier version said it was, but no script imposed it. Write the four-gluon function as -g²/(su) + f, with f = Σ a_kq s^(k-q) u^q.

1. **NUMERICAL (exact arithmetic modulo two primes).** Order Tr D⁴F⁴. For any one of the four supersymmetry labels dropped, g²a20 = (2/5)a00² and g²a21 = (1/10)a00². Here f is the function for gluon orderings with equal helicities side by side. This is the claim we set out to test, and it survived. The referee's separate code, at a third prime, gives the same numbers for every label, with or without reflection symmetry.
2. **NUMERICAL.** Same order, alternating helicities. Dropping label 2 or 3 fixes that function to the same values. Dropping label 4 fixes one combination. Dropping label 1 fixes nothing in it.
3. **NUMERICAL (exact, one prime, solutions saved).** Order Tr D¹²F⁴, any label dropped, **without reflection symmetry**: the change f → f + c(s u (s+u))² is allowed, to first order in c. None of the three saved solutions has reflection symmetry in its sixteen-supercharge part. That sixteen supercharges allow no free number at this order is KNOWN (2601.11705, section 1.1), and our code confirms it.
   - **FALSE as first written.** We said we'd shown this with reflection symmetry assumed. We hadn't. That version is undecided, not disproved.
   - **NUMERICAL:** with reflection imposed, the same type of terms (six scalars only) leaves 0 of 4 numbers free for labels 1 and 4. Label 2 wasn't run.
   - **Open:** the full question with reflection. Five-field terms, terms on fields with spin, and different functions for the two helicity orderings were left out.
4. **NUMERICAL.** Order Tr D⁶F⁴, label 1 dropped, complete test: twelve supercharges leave the same single free number as sixteen, once the condition is imposed.
5. **CONJECTURE.** Orders Tr D⁸F⁴ and Tr D¹⁰F⁴ also match sixteen supercharges. Our test there included only some of the terms twelve supercharges allow, and those freed nothing.
6. **KNOWN**, reproduced here: the sixteen-supercharge relations.
7. **Not trivial.** Twelve supercharges are not secretly sixteen at this order. Without the rule on Z1, five four-gluon numbers are free instead of two. There are also extra terms: 8 five-field ones if the two helicity types are tied with equal coefficients and reflection is ignored (16 untied, 12 untied with reflection, 6 tied with reflection), and 6 six-field ones for each pattern of tagged legs (22 over all patterns, 13 with reflection).

One consequence of claim 1, if the rule on Z1 holds: the two non-string examples that survive with half supersymmetry (infinitely many spins at one mass, and an average of two strings with different tensions) break these relations, so twelve supercharges exclude both. Both were already excluded with sixteen, in 2601.11705. What we add is that twelve are enough.

## How to check it

- `python scripts/verify.py` (about two minutes) recovers the published result, counts the allowed terms in an unrelated way, runs claim 1 for label 1, plants a failure to show the test can fail, and checks the saved solutions of claim 3, including that they lack reflection symmetry. Add `--all` for the other labels (about ten minutes).
- `python scripts/certificate.py data/solution-K6-label1.npz` checks claim 3 alone in seconds.
- `python scripts/higher3.py 6 1` finds that solution from scratch (about 20 minutes, 2.3 GB).
- The [referee's code](referee/README.md) has the search with reflection imposed (`mirror6.py`, about 11 minutes).

It needs numpy and python-flint. [PROOF.md](PROOF.md) explains why the calculation answers the question and what would turn it into a proof.

## Limits

- Claim 1 is exact linear algebra at random momenta modulo a prime, not a written proof.
- Claim 3 is first order in c, at that order in energy only. We haven't shown that the change survives at the next orders or belongs to a complete theory.
- SU(3) R-symmetry is assumed, as the published work assumes SU(4). It matters. Without it, and with the rule on Z1 only, claim 1 is **FALSE**: 93 neutral six-scalar terms are allowed in place of 6, and they fit any a20, a21 and a00² (`referee/nosu3.py`). If the rule is also imposed on the six relabelled copies of Z1, the ratios come back in a restricted test.
- Claims 4 and 5 haven't been checked with separate code.
- The rule is applied to Z1 only. Demanding it for every six-scalar collision might remove the freedom in claim 3. Untested.
- **Not settled:** the open corner left by wave 1 (half supersymmetry, the rule for every six-scalar collision, matter included). It needs couplings of four matter particles that this code doesn't have. It stays with T02-104.

## What it means

The case that "string theory is inevitable" for gluons doesn't need all sixteen supercharges to get started. Twelve already pin the first test. But the published proofs of uniqueness use relations at every order. Without reflection symmetry, one of those fails at Tr D¹²F⁴ with twelve, so those proofs don't carry over as they stand. With reflection symmetry, which the string has, we don't know whether it fails. Whether other conditions, such as positivity and good high-energy behaviour, would close the gap is open. This says nothing about gravity or about the real strong force, which has no such supersymmetry.

## Closest earlier work

We found no earlier example of claims 1 to 5. Searched on 26 December 2026: web search; arXiv listing queries for N=3 or reduced supersymmetry with amplitudes, higher derivatives, six points, scalar parity and string uniqueness; and the titles of all papers INSPIRE lists as citing 2601.11705 (35), 2610.02124 (12) and 2609.29919 (6). An empty search doesn't prove a result is new.

- [2601.11705v3](https://arxiv.org/abs/2601.11705), Elvang, Herderschee, Morales: the sixteen-supercharge relations and the rule on Z1. It also excludes the infinite spin tower and a sum of two strings. Section 3.4.3 says N=4 is "significantly more restrictive than N = 1 or N = 2 SUSY". It doesn't discuss N=3.
- [2610.02124v1](https://arxiv.org/abs/2610.02124), Huang, Wan, Wang, Zhou: all-order proof with sixteen (sections 2.3 and 2.4). The conclusion says its result "motivates a search for analogous projections in theories with less supersymmetry". Its proof compares Z1 with its conjugate inside one superamplitude. With twelve supercharges the two sit in different ones.
- [2612.39162](https://arxiv.org/abs/2612.39162), Huang, Wan, Wang, Zhou (introduction read): asks whether uniqueness "extends to theories with less supersymmetry". Its case is gauge theory with gravity and N=4 in four dimensions, not twelve supercharges.
- [2610.10712](https://arxiv.org/abs/2610.10712), Sung: completions at every multiplicity, sixteen supercharges.
- [hep-th/0110074](https://arxiv.org/abs/hep-th/0110074), Ivanov and Zupnik (abstract and introduction read), and [hep-th/0409286](https://arxiv.org/abs/hep-th/0409286), Samsonov (same): higher-derivative actions with N=3 supersymmetry. The first is abelian. Neither tests six-gluon-family amplitudes against string values.
- [1505.07093](https://arxiv.org/abs/1505.07093), Chen, Huang, Wen, section 2.1 (read in wave 1): asks what reduced supersymmetry would allow, for abelian theories.

**What would change our mind:** a term with twelve supercharges missing from our list, a wrong pole sign that the counts of 6 and 90 terms fail to show, or a condition at six points that the saved solution breaks.
