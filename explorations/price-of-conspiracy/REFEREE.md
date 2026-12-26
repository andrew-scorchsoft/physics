# Referee report on PROOF.md

Written on 26 December 2026 by an AI agent acting as a hostile referee. It read PROOF.md only, not the README, the log or the author's scripts. No human specialist has checked the proofs or this report. My tests are in `referee/`.

## Verdicts

| Item | Verdict | What needs doing |
|---|---|---|
| Theorem A | Holds with a small fix | Say what happens at settings with μ(xy) = 0 |
| Theorem B | Holds | Nothing |
| Lemma (3.3) | Holds | Nothing. Every constant checks |
| Theorem D | Holds, as an asymptotic statement | Small wording fixes. Say how large D must be |
| Theorem C | Holds | Small wording fixes |
| Corollary | Holds after rewording | As written it reads as stronger than the proof |
| Theorem E | The inequality holds. Its hypotheses and the closing sentence need fixing | State three assumptions, and correct the closing sentence |

I found no fatal or serious error, and no cheating strategy that contradicts Theorem D.

## Errors and gaps, most important first

**1. The closing sentence of section 5 leaves out a way out, and slightly overstates the number. Severity: medium.**
- The theorem assumes that outcomes come from a local rule. The sentence "either a rare event, or the hidden variables held at least 103 - k bits" drops that assumption. Ordinary quantum mechanics is a third option. Fix: start with "If outcomes are local, then...".
- log2(10^31) = 102.98, so "at least 103 - k" is not quite true. Write "more than 102.9 - k". Also, "chance below 2^{-k}" should be "at most 2^{-k}".
- These are bits of the pointwise quantity i for that one run of the experiment. They are not a bound on the mutual information, which is an average.

**2. Fixing α before the run matters, and it has a price. Severity: medium.** PROOF.md says "strictly, α should be fixed before the run", but then puts in an observed p-value. That step isn't covered by the theorem. It can be repaired. Apply the theorem at every α = 2^{-n}, with allowance 2^{-k}·(6/π²)/n², and add up. For an observed p-value p, with n = ⌊log(1/p)⌋, this gives i ≥ n - k - 2 log n - 0.72, except with probability at most 2^{-k}. For p = 10^{-31} that is about 88 - k bits, not 103 - k. Quote 103 - k only if α = 10^{-31} was fixed in advance.

**3. Theorem E needs two more hypotheses stated. Severity: medium for the statement, none for the proof.**
- The marginal q(s) must be the same settings distribution that the published test assumes. Otherwise q(λ)q(s) is not in the null, and the step Pr(R) ≤ α fails. If the marginals differ, define i with the assumed distribution in place of q(s).
- "The same kind of local rule" should be "the same rule": one kernel K(o|λ,s), used under both q(λ,s) and q(λ)q(s). With memory, λ should mean what is fixed independently of earlier settings, with the memory placed inside the kernel. If λ includes hidden values updated during the run, then i also counts ordinary memory of past settings, which is no conspiracy.

**4. The corollary is too loosely worded. Severity: medium.** What is proved: for each pure ψ and each δ > 0 there is a number of copies N, a finite game with its own settings distribution, and collective measurements on all N copies, for which any exact local-outcome model needs I(λ;XY) > (1-δ)NS. The corollary should say that
- the information is mutual information, averaged over the settings distribution of that game
- the clash is with quantum predictions for joint measurements on very many copies, not with any experiment done so far. A single CHSH test at the quantum maximum costs only 0.0463 bits per pair, so a theory allowed (1-δ) bits passes it easily
- "one bit per unit is always enough" is shown for pure states only. For mixed states the bound is E_R.

**5. Theorem D only bites at an enormous D. Severity: presentation.** The asymptotics are right, but the paper should give the scale.
- With the stated parameters, the quantum loss bound (2√η + √τ_q)² is above 1, so it says nothing, until D is roughly 1.5 × 10^4. It is still 0.43 at D = 10^6 and 0.18 at D = 10^8.
- In the classical part, the middle-range bound is empty until D is about 10^4, since 50εℓ_2 must be below 1.
- For D ≤ 16 the choice η = D^{-1/4} is at least 1/2, so (1-2η) is not positive and ℓ_2 is not the right cut.
- Since d = 2^D, this is a proof of principle and not an experiment.

**6. Theorem A at settings that never occur. Severity: small.** If μ(xy) = 0, the best p_L may give zero weight to an outcome that p allows there. Then q(λ|xy) = r p/p_L is not a distribution. Fix: ask the model to reproduce p only where μ > 0. Or let λ range over all deterministic strategies, including those with r(λ) = 0, and choose q(λ|xy) freely at such settings. Neither changes the cost.

**7. Small wording points.**
- 3.2, line before (*): "with K the event of a given choice of c" is left over. K is never used there, and is a matrix in 3.3. Delete it.
- (*) needs |1-2η|, or the assumption η ≤ 1/2.
- 3.4: the level-k inequality needs a positive whole number k. Use k = ⌊ℓ_1⌋, then the monotonicity already noted. This is harmless.
- 3.3: the bound (50εℓ)^{ℓ/2} is above 1, so empty, for 1/50 < εℓ ≤ 1/(8e). This is harmless, because 3.4 only uses tiny εℓ.
- Theorem C: "largest value" should be "supremum". Nothing shows it is reached.
- Theorem C: whether players win is **not** a function of (x,y,a,b). It also needs z and the c_i. The proof handles this correctly, but in one compressed sentence. A cleaner version: let V(x,y,a,b) be the chance of winning given those four. Pass (x,y,a,b) through the channel that outputs "win" with probability V, and use data processing.

## Line-by-line checks

**Theorem A.**
- *Cost at least evidence.* The channel for fixed (x,y) works for random responses, and for infinite λ with relative entropy defined through densities. The mixture p_L is local.
- *Cost at most evidence.* Deterministic responses lose nothing. An outcome with p > 0 and p_L = 0 at a setting that occurs would make D infinite, so it is excluded. An outcome with p_L = 0 = p has no λ in the support of r. The normalisation, the identity for D, and the variational formula for I are right. A minimum exists, because the uniform p_L gives a finite value.
- Remark 1 is right.

**Theorem B.** Right, including general local measurements. The cruder bound is right too: take λ = (a,b), so the cost is at most H(λ).

**3.1.**
- The bases depend only on cosets. The joint probability is ẑ(a+b)²/d, and d pairs share each value of a+b, so Pr(win) = Σ_{c in L} ẑ(c)².
- s_q(G(t)) is in the span: G^k is a combination of products of k characters, repeats cancel, and at most k ≤ q indices are left.
- G(t) is exactly standard normal given the c_i. ‖(f-1)sgn G‖ = 2√η. The Hermite weights are the arcsine coefficients, with tail O(q^{-1/2}). With q near D^{1/4} the loss is O(D^{-1/8}).

**3.2.**
- H contains the constant +1 but not -1, so u and -u lie in different cosets. Nothing in the proof needs otherwise.
- Replacing u by uχ_e leaves both questions and both answers unchanged and sends (a,b) to (a+e, b+e). So the factor d is right.
- u is independent of (z, c). The winning set is a union over J, so the union bound is valid even when two J give the same c_J. Alice and Bob may use different sets A and B.

**3.3.** I redid each step.
- Operator norm at most ε(ℓ-1). M = K(I+K)^{-1}. The second term has entries at most (8/7)ε²ℓ ≤ ε/(7e), inside the stated ε/7.
- Surviving terms need 2k ≥ ℓ. The total exponent is at most 2/(8e) = 0.092, below 1/4.
- The Gaussian integral gives 2^{ℓ/2}·2^κ·Π(ℓ+2j), and each factor is at most 2ℓ-1.
- (16/7)·8e = 49.71 ≤ 50.
- Odd ℓ is fine, and there the true value is 0.

**3.4.**
- I opened O'Donnell's book (May 2021 arXiv edition). Section 9.5 states the inequality exactly as used, for k a positive integer at most 2 ln(1/α) and 0/1-valued functions. The bound grows with k exactly while k ≤ 2 ln(1/α).
- The three ranges cover everything, and the contributions are right. The Hoeffding term is doubly exponentially small in √D. The middle range gives 2^{-Ω(D^{5/4})}. The number of sets J is at most (1+m)^q = d^{O(D^{-1/4})}. The final exponent is right.

**Theorem C.** The type and block measurements act on Schmidt labels, so the parties always agree, and what is left is maximally entangled. The leftover has probability at most 2^{D_N}/2^{N(S-δ)} ≤ 2^{-δN}. All of this folds into one local measurement per question. The referee's z and c_i are independent of (a,b,λ) given (x,y), so adding them changes neither side. The final inequality, with the binary entropy at most 1, is right.

**Theorem E.** The change of measure is right. Points where q(λ,s) has no density relative to the product have i = ∞, and are never in the event.

## Attempts to cheat at game G

- **Reading the c_i or z from the cosets.** Each question alone is a uniformly random coset, so neither player alone learns anything. Together the two questions fix zH, but the players can't pool them. Any use of shared structure is a choice of A and B, which the proof covers in full.
- **Lining up with a shared direction.** Each player picks the coset element nearest a shared vector, as in known attacks on Khot-Vishnoi games.
- **Subcube.** Both pick the element equal to +1 on a basis of T. There is exactly one per coset. They win if z looks like some χ_c, c in L, on just D points.

The last two do beat random guessing, which wins with probability E|L|/d. Results with η = 0.1:

| D, m, q | Guessing | Subcube | Shared direction |
|---|---|---|---|
| 8, 4, 1 | 0.019 | 0.144 | not run |
| 8, 8, 1 | 0.035 | 0.105 | 0.089 |
| 8, 8, 2 | 0.135 | 0.198 | 0.184 |
| 8, 64, 1 | 0.225 | 0.261 | 0.260 |
| 12, 12, 1 | 0.0032 | 0.0183 | not run |
| 14, 14, 2 | 0.0065 | 0.0128 | not run |

The gain comes from the correlation between z and each χ_{c_i}, of order 1/√m per point. For the subcube that is a factor of about exp(O(D√(q/m))). It is large when m is close to D, but tends to 1 for m = 2^{√D}. So a very large m is needed, and the paper could say so. This last estimate is heuristic. The bound itself rests on the proof.

## Numerical tests

- `ref_lemma.py`: values of E Π sgn from a Plackett recursion, not simulation, for ℓ = 2, 4, 6 and 8. It uses random, all-equal and random-sign covariances, up to the edge of the hypothesis. The recursion was checked against simulation at large covariances. No violations. The largest ratio of true value to bound was 0.0064, 3 × 10^{-5}, 1.4 × 10^{-7} and 7 × 10^{-10}, so the Lemma is very loose but true.
- `ref_game.py`: the Fourier formula matched brute force to 10^{-12}, for 50 random cases at each of D = 1, 2 and 3. Hill climbing (exact best responses, 24 or 40 starts) for 11 small games up to D = 4 never beat the Fourier union bound, nor the bound from splitting by size. The level-k inequality held on the optimised sets. In these small games the split bound is above 1, so that part tests the algebra and not the strength of the bound.
- `ref_cheat.py`: the table above, by simulation.
- `ref_abce.py`: Theorem A by two unrelated optimisations, one over p_L and one directly over q(λ|xy). They agreed to within 10^{-8} on CHSH (0.046274 bits) and on five random p and μ. Theorem E had no violations in 20,000 exact random toy models with four values of k each. The scale of D in point 5 also comes from here.

## Not checked

- Whether any of this is already published. I did no literature search on novelty.
- The sources cited for E_R = S on pure states, for entanglement concentration, and for "statistical strength". I know these results as standard but did not open the papers.
- Any published experiment's p-value, or whether its null matches section 5.
- Theorem D numerically at the stated parameters. The sizes are far out of reach, so there it rests on the proof alone.
- Whether hill climbing found the true best classical strategies. It gives lower bounds only.
