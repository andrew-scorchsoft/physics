# Second referee report: sections 5, 6 and 7, and the end of section 4

26 December 2026. AI referee (Claude), new to this work, asked to break it. I read PROOF.md only, not the other reports or scripts in this folder. My code is in `referee-2/`. No specialist has checked any of this.

## Verdicts

| Statement | Verdict |
|---|---|
| Section 4 corollary (no discount) | Holds, with a wording fix (W1) |
| Theorem E part 1 | Holds |
| Theorem E part 2 (rewritten) | Holds. Wording fixes W2 and W3 |
| Lemma F1 | Holds. I rederived every constant |
| Corollary F2 | Holds. The bound says nothing for N ≤ 4 (W4) |
| Theorem F | Holds, including 5 · 2^{-m} at n = 3m |
| Text after Theorem F | **One number is wrong (E1).** The comparisons are correct but need context (W5, W6) |
| Corollary F3 | Holds. W7 |
| Theorem G | Holds. W8 |

I found no broken step in a proof, and no classical strategy that beats a bound.

## Error

**E1. Section 6.2, last paragraph. A false inequality, small.** "ω < 3.5 × 10^{-6}" at 60 pairs and m = 20 is false. The formula gives ω(60,20) = 3.5654 × 10^{-6}. Write "ω < 3.6 × 10^{-6}", or "ω ≈ 3.57 × 10^{-6}, which is 18.1 bits". m = 20 is the best split, as claimed. Correct any copy of this number elsewhere.

## Wording and scope

- **W1, section 4 corollary (minor).** "Joint measurements on the N copies" could be read as measurements across both parties. Say "each party measures its own N halves jointly". In the same way, "no measurement on pure states ever needs more than NS" should say "no local measurements on N copies of ψ". The rest follows from Theorem C and Theorem B.
- **W2, section 5, local rule (minor).** "λ is whatever was fixed independently of earlier settings" is confusing, because in the theorem λ is allowed to depend on the settings. The proof only needs λ to exclude anything produced by earlier settings or outcomes, since that belongs in K. It should also say that any private randomness that could influence later settings goes in λ. Then settings that react to earlier outcomes are covered too.
- **W3, "Reading it" (minor).** i is the information in the run that happened, not the average I(λ;s). A model with small I can occasionally have large i. "Held more than about 88 - k bits about the settings used" is right if read that way. Say so.
- **W4, F2 and Theorem F (minor, but say it).** ε_N = 1 for N ≤ 4, so ω(n,m) = 1 whenever n - m ≤ 3, and the bound proves nothing. With the best m it's 0.75 at n = 6, 0.43 at n = 9 and 0.22 at n = 12.
- **W5, comparison with CHSH and the magic square (moderate, about fairness).** The numbers are right (see below). But the new game sends each player one very large question, and the two questions are strongly correlated, because both contain M. The CHSH and magic square figures use independent local questions. So the referee needs a shared secret M that reaches both sides late enough, and two separate random number generators can't do the job alone. That matters for closing loopholes and for any real test. The game in Theorem D has the same feature. Say it next to "one-run test". A fair summary is that evidence per pair tends to at least 1/3 bit, against at most 0.085 for repeated magic squares and 0.046 for CHSH. All three grow in proportion to the number of pairs, so the gain is a constant factor of about 4 or 7. It isn't a new kind of growth.
- **W6, "gives about n/3 - 2 bits" (minor).** This is a proved lower bound on the evidence for ideal play, so write "at least".
- **W7, F3 (minor).** "Known patterns" means a list fixed by M before the answers arrive. The proof needs exactly that. It would fail if the list could depend on x and y beyond M, or on the answers. The players win for certain only if the promise "at most t bad pairs" is certain. With random noise, subtract the chance of more than t.
- **W8, Theorem G (minor).** All the evidence comes from Alice and Bob, with the other parties helping. It says nothing about models where some parties may share quantum or nonlocal resources. "Fully local" already says this, but a reader could take "many parties" to mean more.

## What I checked, step by step

**Theorem E.** The ratio of the two joint distributions is exactly 2^i, because K cancels. So Pr(R and i < t) ≤ 2^t α. If i is infinite the event i < t excludes it. For part 2, the allowance at level n is k + 2 log n + log(π²/6), and the failure chances add up to 2^{-k}. At 10^{-31}, n = 102 and the bound is 87.94 - k, so "about 88 - k" is right.

**Fourth moment.** arXiv 1609.08172 is the right paper: Zhu, Kueng, Grassl and Gross, "The Clifford group fails gracefully to be a unitary 4-design". Its Corollary 1, equation (68) and Table 1 give, for stabiliser states (where equation (77) is saturated at α₊ = 1/d), β₊ = 6/[d(d+1)(d+2)] and β₋ = 24/[d(d+1)(d+2)(d+4)]. PROOF.md has b = β₋ and b + c = β₊. They agree exactly. The paper doesn't print the formula in the b, c form, so cite "Corollary 1 and Table 1". I also checked the whole operator identity on four copies for N = 1 and 2 (error below 10^{-15}), and ⟨φ|M|φ⟩⁴ against 40 random Hermitian M for each of N = 1, 2 and 3.

**Lemma F1.** The bound (†), the Jensen step and "add the other d - 1 states" are right. The fourth powers are non-negative, and a uniform basis followed by a uniform state in it is a uniform stabiliser state. Each of the five sums is right with its constant, and they total 20dμ² + 4dμ/(d+1)². Dividing by 24d² gives the stated line. Tested on 60 sign rules for each N ≤ 3, no sum went above its bound. The m_P⁴ and t_2² bounds are met with equality at N = 1. Both cases of the split are right for every d ≥ 2.

**Corollary F2.** The identity ε = μ d(d+1)/(d-1) is exact.

**Reduction to N = n - m + 1.** This was the likeliest place for a gap, and it's sound.
- Every maximal x containing M' splits as M' plus x ∩ C, and x ↔ x ∩ C is one-to-one. So a uniform x gives a uniform x ∩ C.
- s_x restricted to C is a genuine joint eigenstate of x ∩ C. The rule may be different for each M' and C, and F2 allows any rule.
- A change of sign convention for P flips both players' values, so the product ψ_A ψ_B doesn't change and neither does ψ².
- (M,P) has the right distribution, because the Clifford group acts transitively on such pairs.

**Quantum side.** P → Pᵀ respects products of commuting Paulis, so Bob's reported signs do form a valid eigenstate of y. Direct simulation with Bell pairs, exact probabilities: the win probability is 1 for every (x,y,M) at n = 2, and for every M in 1,500 random (x,y) pairs at n = 3. It's still 1 under the F3 rule with a random Pauli error on one pair.

**n = 3m.** √15/√2 · 9/7 = 3.52 < 4 for all m ≥ 1. The true constant tends to 3.74, so 5 is safe.

**Comparisons.** CHSH gives 0.046274 bits per pair by direct minimisation, so 2.78 for sixty. For the magic square, a linear program finds a local model with p_L ≥ (8/9) p at all nine settings. So the evidence is at most log(9/8) = 0.1699 bits per game **for any distribution of settings**. The product of n copies of that p_L is a local model for repeated and for parallel play. So 30 games give at most 5.098 bits of average evidence either way, and "at most 5.1" is right.

**F3.** For a fixed error E there's a shorter argument: multiplying Bob's signs by E's pattern turns "mismatch = e" into the original game, so the bound is immediate. The written proof is also right and is more general, since e(M) can be any function of M. So the referee's list may depend on M.

**Theorem G.** Literal simulation of three parties sharing three GHZ copies, with one random choice of u and z: after dividing out χ_κ, the label c has probability ẑ(c)² to 10^{-16}. Parties 3 to k can't usefully correlate with λ. With no input, their strings are fixed by λ, and Bob can absorb the shift because v_B χ_κ stays in his coset. Theorem D applies with D = N, since the shared state has dimension 2^N, and N → ∞ is the limit needed. The upper bound is right for fully local models: the mixture is fully separable, its relative entropy distance is exactly 1 per copy, and Remark 1 of section 1 covers many parties.

## Attempts to beat the bounds

Largest ε over all sign rules:

| N | Largest ε found | ε_N in the proof | How |
|---|---|---|---|
| 1 | 1 | 1 | by hand |
| 2 | 111/135 = 0.8222 | 1 | exhaustive, all 4^15 rules up to Pauli symmetry |
| 3 | 0.7511 | 1 | local search, 200,000 starts, same best value in 78% |
| 4 | 0.5212 | 1 | local search, 40 starts |
| 5 | 0.3647 | 0.7288 | local search, 12 starts |
| 6 | 0.2496 | 0.4995 | one unfinished local search, so a lower figure than the true maximum |

The ratio per qubit is close to 2^{-1/2}. So d^{-1/2} may be roughly the right size, with a constant about half of √15. That's a guess from small N, not a result.

Direct search on C(n,m), scoring the game itself without the proof's formulas. "Sharper bound" puts the best ε found above into the same reduction. It's exact at N = 1 and 2, and it relies on the N = 3 search.

| Game | Best classical found | ω(n,m) | Sharper bound |
|---|---|---|---|
| C(2,1) | 0.9111 | 1 | 0.9111 |
| C(3,1) | 0.8756 | 1 | 0.8756 |
| C(3,2) | 0.6423 | 1 | 0.8667 |
| C(4,1) | 0.7606 | 1 | |
| C(4,2) | 0.6754 | 1 | 0.8133 |
| C(4,3) | 0.4188 | 1 | 0.8444 |
| C(5,1) | 0.6824 | 0.8644 | |
| C(6,1) | 0.6248 | 0.7497 | |

The C(5,1) and C(6,1) rows come from the ε search, since for m = 1 the best win probability is exactly (1 + largest ε)/2. The games small enough to search directly all have ω = 1, so comparing with ω there tests nothing. The sharper bound is the real test of the reduction, and it's met exactly at C(2,1). With an arbitrary required mismatch e(M), the best I found was also within the per-pattern bound.

## Not checked

- Sections 1 to 3 and the proof of Theorem C, beyond what sections 4 and 7 use. I took Theorem D as given.
- Whether F1, F2, the game or Theorem G has appeared before.
- The other numbers in section 4 ("How large is very many?").
- Any game with m ≥ 2 where ω < 1. The smallest is n = 6, m = 2, too big for my direct search. There I rely on the proof.
- The best values for N ≥ 3 are from searches, so larger ones could exist, though not above the proved bound.
- Faults inside the measuring circuits, which the document already leaves out.
