# Can we build a blurry network that obeys relativity?

Builder's report, 26 December 2026. Arguments are in [PROOF.md](PROOF.md). Corrected after a [referee's report](../referee/REFEREE-BUILD.md). The referee didn't check the clock or volume figures. **Nothing here meets the breakthrough bar.**

**Rung reached: 2, but only by borrowing ordinary spacetime.** Rung 3 fails exactly. A near version works for statistics, not for boosts.

## Rung 1: easy, and not really a network

- In a free field's vacuum, each observer can have their own counter with values 0, 1, 2, ... and a mean of 1/sqrt(pi) - 1/2 = 0.064, for a massless field in 3+1 dimensions with one choice of smearing. All observers get the same statistics (PROVED).
- "No longer for you than for me?" has chance 1/2 for each of three observers, so the sum is 3/2. That's for the smooth reading before rounding. For the whole-number counts it's about 2.8, because most comparisons are ties. It gets there because two observers can both be right (31% of the time at 0.9c), which can't happen for one shared link.
- This is a relabelled field: the observers read different things, and an ordinary random field gives the same chances.
- **The escape in the brief is empty (PROVED).** If E_i + E_j <= 1 and the state is symmetric, each answer is a pure coin toss, linked to nothing measurable.
- **A blurry link can't be a vector (PROVED, and the referee has a shorter proof).** If its duration follows t = u.x, even as non-commuting operators, then in a symmetric state it's 0.

## Rung 2: sharp, but distance was put in by hand

Relative spread of a clock that adds up readings (NUMERICAL, two methods agree):

| How it adds up | Spread |
| --- | --- |
| Well-separated ticks | 4.1/sqrt(n) |
| Closely spaced ticks, sharp ends | 14/n |
| Closely spaced ticks, smooth window L | 7.2/L^2 |

Volumes scatter as L^(-d), where d is the field's scaling dimension (KNOWN). A sprinkling gives L^-2, so blur is worse for d = 1 and better above 2. But flat spacetime was needed to define the readings, so they don't create distance.

## Rung 3: how many states?

| What must hold | States needed per link | Status |
| --- | --- | --- |
| Exact symmetry, small regions inside finite larger ones | Impossible, even if regions move | PROVED |
| Continuous boosts, nearly right on every state (small error) | Impossible: they'd do nearly nothing | PROVED, KNOWN in substance (Kazhdan) |
| Boosts right only on the link's own states, up to rapidity h | At least a constant times (k0 e^h)^2 | PROVED, if one family of null rotations acts exactly. The referee has a proof without that condition, which nobody else has checked |
| Only the statistics between pairs of observers, to error e | Grows as h/e^2 | Enough: PROVED, KNOWN method. Necessary, up to a log: from a theorem of Alon's |

Here 1/k0 is the smallest null rotation the link notices, so it measures blur.

**For boosts, the number of states still grows like exp(2h).** Blur divides it by the blur squared. States aren't links, though: exp(2h) states need only about 2.9h qubits, while exp(2h) definite links need that many bits. So this doesn't say blur costs as much as definite links. Keeping low spins alone grows the same way (NUMERICAL): 0.44 e^(2h) states for a 10% loss, or 0.0006 e^(2h) for a very blurry link.

**Statistics need fewer states.** At rapidity 20 and error 0.1, 280,000 states are enough, against at least 7 x 10^13 for real boosts. So a finite link can look relativistic to every pair of observers up to a very high speed. But the boosts themselves don't survive. In a test with 100 states, typical errors stayed near 0.1 from h = 2 to 4, while the best possible boost fell from 0.97 to 0.53 (1 is perfect).

**The dull explanation:** a space can hold exponentially many nearly perpendicular states, and an error e hides small overlaps. This "overlapping qubits" idea (arXiv:1701.01062) has already been used to imitate de Sitter space (arXiv:2304.02673).

## What was already known

- Goheer, Kleban and Susskind (hep-th/0212209) prove the exact clash for de Sitter symmetry, with the same null-rotation idea.
- Kazhdan's theorem (quoted in arXiv:1010.0565) and Shtern's work on near-representations probably cover much of our "nearly nothing" result.
- We found no earlier example of the (k0 e^h)^2 bound, or of the contrast between statistics and boosts. The search was short (web and arXiv, 26 December 2026) and needs repeating.

## What this points to

- **Ruled out:** blurry links that are still shared vectors, and continuous boosts that nearly work on every finite-system state.
- **Left:** finite states with symmetry only in simple statistics. The symmetry would fail for very complex measurements, not at high energy. Rung 4 is untested.
- **Gaps:** the statistics model covers one link at one event, with no motion or distances.
- **Observable:** nothing yet.
