# Referee report on T18-01

Written by an AI referee that did not do the work. 2026-12-26.

**Verdict: holds, with fixes.** I couldn't break the mathematics. The two-line core of Theorem 2 is correct, and I got the same result by a different construction written before I opened `PROOF.md`. The fixes concern scope, credit and wording. The main theorem can also be made noticeably stronger, almost for free.

## What I tried

| Attack | Outcome |
| --- | --- |
| Own construction, before reading theirs: phase space dual to the free Lie algebra of the readings, cut off after double brackets (`scripts/referee/independent.py`, exact fractions) | Agrees. 606 identities, including finite-kick responses, no failures |
| Use nested (Keldysh) ordering instead of equal-weight ordering for the third moment | Still works. Same script |
| Zero-spread counterexample | Real in both orderings, for suitable time orders. With `Z, X, X` on spin up the equal-weight average is 1/3 where a classical model needs 1 |
| Look for a second obstruction from responses when the covariance is singular | None. `K - Om mu` always vanishes on zero-spread directions, as claimed |
| Jacobi identity, signs, count of six real numbers, Kubo signs | All correct by hand |
| Smuggled signalling between commuting readings | None, and the truth is better than the author says (below) |
| Theorem 3: signs, integration by parts, range of the ratio, passivity | Correct. Two wording gaps (below) |
| Theorem 3b: affine argument | Correct. Two copies are enough |
| Theorem 4: the "onto" argument, causality of the response fields, closure step | Correct. Taking `D_t = d_t p` is the right move, and the lower bound on the smeared polynomial holds because the top-degree part is fixed |
| `python verify.py` | All passed in 34 seconds. Output matches the README |

My first run showed 9 failures. That was my bug: a SymPy routine had turned one large fraction into an approximate root. With it removed there are none.

## What broke

Nothing in the proofs. These statements are wrong or too loose as worded.

1. **The headline claim leaves out "finite list of readings".** Theorem 2 is about a finite list, and the README says so only under Limits. The claim must say it, or use the stronger version below.
2. **"Positive" must read "positive definite".** Every quantum covariance is positive semidefinite, including the ones that fail. The author's exact criterion is the right thing to quote: it works exactly if and only if no zero-spread combination has a nonzero third moment.
3. **Theorem 1 says "all third moments exactly".** Only *central* third moments are exact. With variances padded by eps^2, a raw moment with a repeated reading, `E[x x y]`, shifts by `eps^2 E[y]`. See `commuting.py`.
4. **Theorem 3, "duplicate wells".** Copying a well also copies its contribution. The code adds wells with zero amplitude, which is right. The proof should say that. It should also say that the phase space is several disconnected pieces with a random label, not one connected mechanical system.
5. **"Newton-style mechanics" oversells Theorem 2.** The quantities are quadratic polynomials that include the momenta, and nothing moves until it is pushed. "Hamiltonian mechanics" is accurate.
6. **"In every operator ordering" needs one more sentence.** Classical quantities have no order. What is matched is the average, plus Poisson brackets in place of `-i` times commutators. All six orderings can then be worked out from those numbers.
7. Small: the bound `E X^4 >= 1/(9 eps^2)` applies to at least one of the two X readings. The finite-kick check allows an error of about 0.02, which is weak for the response of size 0.043, though the actual agreement is 1 part in 500.

## Credit

I opened arXiv:1308.4239v2. The author's section numbers are right and the summary is fair, but it leaves out two things.

- **The falsity of "always exactly" was already published.** Section IV gives the GHZ example with `<(A+B)^2> = 0` but `<AAA> = <BBB> = 1`, and says "third order correlations may violate noncontextuality for specific states". The one-qubit example is simpler, not the first. Label it KNOWN in substance.
- **Appendix C proves an exact result at zero spread.** For separated observers choosing between settings, every *measurable* (commuting) correlation up to third order has an exact local model, even if the covariance is singular. The author's Theorem 1 only gives "to any accuracy" there. It should cite this.

In fairness to the author, the README already calls Theorem 1 a short corollary. In fairness to 1308.4239, it never discusses responses or brackets, so Theorem 2 isn't in it.

## Closest earlier work the author missed

- **Ballesteros, Gambin Egea and Perez Rodriguez, [arXiv:2604.18416](https://arxiv.org/abs/2604.18416)** (April 2026, v2 November 2026). Most important omission. The abstract says that even if classical and quantum correlations "are enforced to agree at a specific time during inflation", they "will differ at the end of inflation, provided that interactions are relevant", with the tree-level bispectrum as an example. There is no contradiction. They keep the **same Hamiltonian** and swap commutators for Poisson brackets, while Theorem 2 designs a different one. A reader will think they conflict, so the README must explain this. The same abstract says classical evolution from a finite time "does not imply the appearance of poles", which also weakens the Green and Porto test the README discusses.
- **Bartlett, Rudolph and Spekkens, [arXiv:1111.5057](https://arxiv.org/abs/1111.5057)** (abstract and introduction). Classical phase-space mechanics with limited knowledge reproduces all of Gaussian quantum mechanics. It is the natural ancestor of Theorem 2 at second order for linear systems.
- **Bednorz, Belzig and Nitzan, [arXiv:1104.4126](https://arxiv.org/abs/1104.4126)** (abstract). Fourth-order time correlations violate macrorealism in a two-level system.

Also checked: Campisi, arXiv:2508.12797, does treat decreasing functions of the energy as the passive classical states, and cites Gorecki-Pusz and Daniels. The author's report of it is fair. Green and Porto, arXiv:2001.09149: the assumptions are quoted correctly. The full text of Gorecki and Pusz didn't open for me either. A search engine quotes its abstract as saying ground and Gibbs states are "essentially the only passive states". The short proof in Theorem 3 stands without it, but the clash with that sentence should stay flagged.

I searched for classical models of response functions and double commutators, Lie-Poisson versions, coherent control, the origin of the primordial bispectrum, and low-order certification papers from 2025 and 2026. I found no earlier statement of Theorem 2. That isn't proof that there is none. The algebra is short enough that a specialist in Poisson geometry could fairly call it an exercise.

## The theorem can be stronger

These are my additions, offered to the author. Each has a short proof.

**A. One system for every observable at every time. PROVED.** Take a quantum system with d levels and a state of full rank, such as any Gibbs state. Apply Theorem 2 to a basis of the d^2 - 1 traceless Hermitian operators, and define the partner of any other operator by linearity. A zero-spread combination V would need `V rho = 0`, so V = 0, and the covariance is positive definite. All the data are linear in each operator. So one classical model matches all one-, two- and three-point functions of **all** observables at **all** real times, exactly. `all_times.py` checks 2, 3 and 4 levels, with mismatch about 1e-14.

**B. It can run by itself, without a clock. PROVED, for the same finite systems in a stationary state.** Use the cotangent bundle of the free step-3 nilpotent Lie group on those d^2 - 1 generators. A readout is the momentum function of its generator, so brackets of readouts follow the free Lie algebra. Free evolution rotates the generators, extends to a group automorphism, and lifts to the cotangent bundle as the flow of a time-independent Hamiltonian linear in the momenta. The data don't change under it, so averaging the starting distribution over the closed group of rotations makes the state stationary without spoiling any average. The energy still has no lowest value, so the author's open question about a bounded energy remains.

**C. Separated readings stay separate. PROVED.** If two operators commute then `Om_ij = 0`, `K_ij,k = 0` and `L_ij,k = 0` for all k. The author's formula then gives `{X_i, X_j} = 0` at **every** point of phase space, not just on average. Pushing one can't affect the other, at any strength. Checked exactly on 20 two-qubit cases in `commuting.py`. The README's "no claim about locality" can be improved.

**D. A quantum field in its vacuum needs no "to any accuracy". PROVED, given the Reeh-Schlieder theorem.** Take a finite list of smeared fields in one bounded region. If a combination V has zero spread then V acting on the vacuum gives zero. For local fields C' in a spacelike separated region, `<C' vac, V B vac> = <V C' vac, B vac> = <C' V vac, B vac> = 0`. The vectors `C' vac` are dense, so `V B vac = 0` for every local B, and all third moments involving V vanish. The author's exact criterion is met. The awkward exception can't occur for local measurements on a vacuum, which is the case the project cares about most.

## Required fixes

1. Restate the claim with "any finite list of readings" and "positive definite", or adopt A.
2. Credit 1308.4239 Section IV for the falsity of the exact version, and Appendix C for exactness with separated observers.
3. Discuss arXiv:2604.18416 and say plainly that the imitator uses a different Hamiltonian from the original system.
4. Correct Theorem 1 ("central third moments") and Theorem 3 (wells of zero amplitude, disconnected phase space).
5. Replace "Newton-style", and add the sentence about orderings.

## What would change my mind

A paper before 2026 that gives a classical Hamiltonian model with matching first and second brackets would move this to "already known". A quantum data set with positive definite covariance that fails one of the exact identities would break it.
