# Referee report on EFFICIENT.md (D110)

27 December 2026 · AI-assisted, no specialist review · One referee, working from the sources, with its own code. The author's reasoning was available, so this is not a blind check.

**Summary verdict.** I re-derived every step of Results A, B, B′ and C and found no error that changes a statement. Theorem A(i), the claim that the block score is valid against every local model when all block questions are handed out at once, holds as written. The proof lets each block's answer depend on every question, and Lemma A4 is built to control exactly that. Theorem B is a correct, elementary reduction. Its conclusion holds only under the LPN assumption and the public-coin referee model, as the note says. Section 6 below lists wording and presentation fixes. None of them changes a constant. I would relabel A as "PROVED, checked line by line by one referee". The numbers back up the intermediate inequalities, but the final constant $C_b^k2^{-m}$ cannot be tested at any size small enough to search exhaustively (Section 3).

On significance: A is a sound, narrow result about one game family. B is a clean remark of the familiar "information present but hard to compute" kind, here applied to the referee of a Bell test. Neither is a breakthrough.

## 1. Verdict per item

| Item | Verdict | How checked |
|---|---|---|
| A2 (one-block fourth moment) | PROVED, correct | Fourth-moment formula re-derived (§2.1) and confirmed exactly for 1–3 qubits. The A2 bound was re-derived from it and tested |
| A3 (tensorisation) | PROVED, correct | Induction re-checked line by line, plus my own enumeration on block pairs (1,1), (1,2), (2,2), (2,3) |
| A4 (product contextuality) | PROVED, correct | Every inequality and the induction algebra re-checked. No non-vacuous numerical test is possible ($b\ge4$, $r\ge2$ is out of reach) |
| Decoupling (Bankston Prop. 2) | Correct | Source opened. Its Definition 8 uses absolute values of eigenvalues. Spectrum computed for $b=2,4$ |
| Efron–Stein step | Correct | Re-derived. Checked numerically for every $P$ and every outside conditioning, for $b=2$, $k=2$ |
| A1 assembly and $C_b$ | Correct | Constants re-computed. At $k=1$ it reduces exactly to F01 Corollary 7 |
| $\mathbb E_LT\le1$ for every local model, all blocks at once | Correct | Follows from A1 by convexity. Cross-block correlations are covered (§3) |
| Expected log score (A ii, iii) | Correct | Re-derived |
| A0 (sequential) | Correct, routine | — |
| B (LPN reduction) | PROVED, correct; conclusion conditional on LPN | Every step re-derived. The model assumptions are made explicit in §4 |
| B′ | Correct | — |
| C | Correct, but the table overstates it | §5 |

## 2. Lemma-by-lemma

### 2.1 The fourth-moment formula behind A2 (re-derived)

Zhu, Kueng, Grassl and Gross, [arXiv:1609.08172](https://arxiv.org/abs/1609.08172) (abstract opened), state that the fourth tensor power of the Clifford group "affords only one more invariant subspace" than the unitary group, and that "that additional subspace is a stabilizer code". On $\mathrm{Sym}^4$ the Clifford-invariant operators are therefore spanned by $\Pi Q$ and $\Pi(1-Q)$, with $Q=d^{-2}\sum_PP^{\otimes4}$ a projector. So
$$\mathbb E_\phi\phi^{\otimes4}=\alpha\Pi+\beta\,\Pi Q .$$
Two linear conditions fix $\alpha$ and $\beta$.

* $\operatorname{tr}\Pi=\binom{d+3}4$. Expanding $\Pi=\frac1{24}\sum_\sigma W_\sigma$, the identity contributes $\sum_\sigma d^{\#\text{cycles}}=d(d+1)(d+2)(d+3)$. A non-identity Pauli contributes only through permutations whose cycles all have even length: three of type (2,2), giving $d^2$, and six 4-cycles, giving $d$. Hence $\operatorname{tr}\Pi Q=\frac{(d+1)(d+2)}6$.
* Trace one: $\alpha\operatorname{tr}\Pi+\beta\operatorname{tr}\Pi Q=1$.
* $\langle\phi^{\otimes4}|Q|\phi^{\otimes4}\rangle=d^{-2}\sum_P\langle\phi|P|\phi\rangle^4=1/d$ for every stabiliser state. So $(\alpha+\beta)\operatorname{tr}\Pi Q=1/d$.

Solving gives $\alpha=24/[d(d+1)(d+2)(d+4)]$ and $\beta=6/[(d+1)(d+2)(d+4)]$, exactly the coefficients F01 quotes.

**Numerical check (independent code).** I enumerated all stabiliser states on 1, 2 and 3 qubits (6, 60 and 1080). For random Hermitian $B$, traceless and not, I compared $\mathbb E\langle\phi|B|\phi\rangle^4$ with $\alpha\operatorname{tr}\Pi B^{\otimes4}+\beta d^{-2}\sum_P\operatorname{tr}\Pi(PB)^{\otimes4}$. The largest relative error was $1.3\times10^{-15}$.

**From the formula to A2.** I re-did the F01 Lemma 4 chain: $\operatorname{tr}\Pi B^{\otimes4}\le9\mu^2/24$; $\sum_Pt_2^2=\sum m^4$; $\sum_P\operatorname{tr}(B^2PB^2P)=d\mu^2$; and the Cauchy–Schwarz step for $t_3$. The bracket is at most $4\sum m^4+20d\mu^2$. The total is $(14\mu^2+\sum m_Q^4/d)/[d(d+1)(d+2)(d+4)]$, which is the line EFFICIENT quotes. Substituting $\mu=d\sum\beta^2$ and $m_Q=d\beta_Q$ gives A2. **Verdict: correct.** The commutant structure comes from ZKGG and was not re-proved here. It is confirmed numerically for $n\le3$.

In my enumeration (Gaussian, Cauchy and sparse coefficients) the largest ratio of the two sides of A2 was 0.083, 0.199 and 0.323 for 1, 2 and 3 qubits. The extreme case is a single Pauli, where the ratio is $\frac{1/(d+1)}{14/d^2+1/d}$.

### 2.2 Lemma A3

The order of proof is right. A2 gives (3) for $s=1$. The Gaussian trick, $(\sum Y_j^2)^2=\frac13\mathbb E_g(\sum g_jY_j)^4$ together with $\mathbb E(g^{\mathsf T}\Gamma g)^2\le3(\operatorname{tr}\Gamma)^2$ for $\Gamma\succeq0$, turns this into (3V) for $s=1$. The induction then proves (3V) for every $s$. Block 1 contributes the terms with $1\notin T$ through the index $(j,P_1)$, and the terms with $1\in T$ through the index $j$ with the factor $d^{-1}$. I checked the bookkeeping. **Correct.**

*Suggested fix:* say explicitly that the induction is on (3V), and that (3) is its single-array case.

*My check:* exact enumeration for block pairs (1,1), (1,2), (2,2) and (2,3) qubits, with Gaussian, rank-one and 5%-sparse arrays. The largest ratio was 0.024.

### 2.3 Lemma A4

Step by step:

* $G/D=\mathbb E_x[w\langle\phi_x|A|\phi_x\rangle]$. True.
* $(G/D)^4\le\mathbb E\langle A\rangle^4$, since $|w|\le1$. True.
* Adding the other $D-1$ states of the product basis gives $D\,\mathbb E_\phi\langle A\rangle^4$, with $\phi$ a product of independent uniform stabiliser states. True: a uniform $x_i$ together with a uniform eigenstate is a uniform stabiliser state.
* (3) with $b_P=t_P/D$ gives $G^4\le\sum_T14^{r-t}d^{-(r-t)}\sum_{P_T}(\sum_{P_{T^c}}t_P^2)^2$. I re-derived the powers of $d$.
* For $T\ne\emptyset$: $t_P=\mathbb E_{x_T}[\mathbf 1\{P_T\in x_T\}u_{x_T}(P_{T^c})]$, where $u$ is an $(r-t)$-block instance with weight $w\,s_x(P_T)\in[-1,1]$ and parameter $x_T$. Cauchy–Schwarz gives $\sum_{P_{T^c}}t_P^2\le(d+1)^{-2t}g_{r-t}$. True.
* Induction: $\gamma^{3r}\le(14\gamma)^r+(14\kappa+d^{-1/2})^r-(14\kappa)^r$. If $\gamma=c\kappa$ with $c\ge1$, the right side is at most $\gamma^r(14+d^{-1/2}/\kappa)^r$, because the difference equals $(c^r-1)[(14\kappa+\delta)^r-(14\kappa)^r]\ge0$. Then $\gamma^2<15$, a contradiction. True.

"Trivially $g_r\le1$" deserves one line. It holds because $|t_P|\le\Pr(P\in x)=(d+1)^{-r}$ and $\sum_P|t_P|\le((d-1)/(d+1))^r$. The induction does not actually need it. **Verdict: correct.**

A4 cannot be tested non-vacuously. For $d=4$ the bound $(\sqrt{15}/2)^r$ exceeds the trivial bound 1. For $d=16$ and $r=2$ the input space has about $5\times10^6$ points per player.

### 2.4 Decoupling

Bankston, [arXiv:2212.09933](https://arxiv.org/pdf/2212.09933) (PDF text extracted), Definition 8: "We will call the second largest element of $\{|l|\mid l\in\mathrm{Spec}(G)\}$ the spectral parameter … $\lambda/\max\mathrm{Spec}(G)$ the spectral ratio." So negative eigenvalues are included. Proposition 2 gives $\log R(G_w)=-n/2$, exactly, via Propositions 4.1 and 6.4(iii) of his reference [13].

My check uses the isomorphism between $G_P$ on $b$ qubits and the Lagrangians of $P^\perp/P$ on $b-1$ qubits, adjacent when they meet in dimension $m_b-1$. The normalised spectra are $\{1,-\tfrac12\}$ for $b=2$ and $\{1,\tfrac14,\tfrac1{28},-\tfrac1{14}\}$ for $b=4$. So $\lambda=2^{-m_b}$ in both cases. **Correct.**

### 2.5 Efron–Stein step and the assembly of A1

Given $P\in M$ with support $S$, the blocks outside $S$ are unconditioned and independent of the blocks in $S$. Given the outside blocks, $(x_S,y_S)$ is a product of uniform edges of the $G_{P_i}$. Each one-block Markov operator fixes constants, preserves mean zero (the two marginals are equal), and has norm $\lambda$ on the mean-zero space. So $\langle f,Kg\rangle=\sum_U\langle f_U,K_Ug_U\rangle$ with $\Vert K_U\Vert\le\lambda^{|U|}$, and $\Vert f_U\Vert\le\Vert\mathbb E[f\mid x_U]\Vert$. **Correct.**

Next, $\mathbb E[f\mid x_U]=(d+1)^{|S\setminus U|}t_{P_{S\setminus U}}$ for an A4 instance on $S\setminus U$, with weight $s_x(P_U)$ and parameters $(x_U,x_{S^c})$. This uses $\Pr(P_j\in x_j)=1/(d+1)$ and the fact that the conditional law of $x_j$ is uniform over Lagrangians containing $P_j$. Summing over $P_U$ gives $(d^2-1)^{|U|}$ on each side. Cauchy–Schwarz over $P$ and the outside blocks then gives the stated factors. I re-computed $\lambda\pi(d^2-1)=1-2^{-m_b}$ and $\pi(d+1)^2/\sqrt d=(1-d^{-1/2})(d+1)/(d-1)$. Summing $(1+a)^{|S|}$ over $S$ gives $C_b^k$. At $k=1$ this is exactly F01 Corollary 7's $2+\sqrt{15}(2^n+1)/(2^n-1)$. **Correct.**

*Suggested fix:* the published paragraph compresses three facts into "Cauchy–Schwarz over $(P,\text{conditioning})$ and Lemma A4". Spell out (a) the conditional law of $x_{S\setminus U}$, (b) the factor $(d+1)^{|S\setminus U|}$, and (c) where $(d^2-1)^{|U|}$ comes from.

## 3. The crux: can a local model correlate answers across blocks?

**Analytic answer.** No local model beats $C_b^k2^{-m}$ for a fixed shift. A deterministic local rule for the block design is a map from $x=\oplus x_i$ to a joint eigenstate of $x$. Every joint eigenstate is a product of block eigenstates, and each factor may depend on all of $x$. A4 is stated for exactly such rules. The weight $w$ absorbs the signs from the other blocks, and the "further fixed parameters" absorb the questions from the blocks being conditioned on. Shared randomness is handled by convexity. Bob's shift by a fixed $e$ is a relabelling. So $\mathbb E_LT\le1$ holds for every local law with the stated question law. I found no gap.

**Numerical test (my code).** For $b=2$ ($m_b=1$, 15 Lagrangians, 90 ordered question pairs):

* One block: exact classical value $8/9$ (MILP, solved to proven optimality). The factor over guessing is $2^{m_b}\omega=1.78$.
* Two blocks: 225 questions and 16 answers per player. I ran alternating best responses from 300 random starts, then an iterated local search with 2114 kicked restarts. Both found exactly $64/81=(8/9)^2$ and nothing higher. A CP-SAT feasibility search for value $\ge6401/8100$ returned UNKNOWN after 300 s, and HiGHS made no progress. **So the exact two-block value is not certified.** Status NUMERICAL: no cross-block gain found at $b=2$, unlike parallel CHSH, where my brute force reproduces $10/16>9/16$.
* **The requested comparison with $C_b^k2^{-m}$ is vacuous at every size that can be searched exhaustively.** $C_2^2/4=17.9$ and $C_4^2/16=2.55$. The first non-vacuous case, $b=6$, has $9.8\times10^6$ Lagrangians per block. So the numbers test the proof's intermediate inequalities, not its final constant.
* **Intermediate inequalities at $b=2$, $k=2$.** I tested four strategies: the best found, the product of the single-block optima, and two random ones. The per-$(P,\text{outside})$ Efron–Stein inequality was never violated (largest excess 0). The assembled Efron–Stein/Cauchy–Schwarz bound held for every support $S$. For example, for the best strategy: $2^m\omega=3.16\le\sum_P\Pr(P\in M)|c_P|=3.16\le$ assembled bound $4.86$.

**What would still falsify A1.** A local strategy for $b\ge6$, $k\ge2$, winning a fixed shift with probability above $C_b^k2^{-m}$. Given the checks above, this would need an error in ZKGG's commutant structure for $n\ge4$ or in Bankston's Proposition 2. Both are published, and both match my numerics where checkable.

## 4. Theorem B

**Model.** As written, the referee sees $(x,y,a,b)$ in canonical form plus fresh randomness. Recommended addition: any coins of the setting generator that the referee sees must be efficiently resamplable from $(x,y)$. The canonical sampler in Step 2 has this property, which is why $D$ can simulate it. "Public coin" should be defined that way, not informally.

**Reduction.** Lemma B1(a)–(c) are correct. Rank deficiency forces a nonzero Z-type vector into $M$. The isotropy equations $h_i\cdot v_j+h_j\cdot v_i=0$ are independent for full-rank $H$, so every completion is a basis. Steps 1–3 reproduce $P$ exactly, conditioned on full rank, when $z=H\varepsilon$, because $[(0,\varepsilon),(h_i,v_i)]=\varepsilon\cdot h_i$ involves only $H$. They reproduce $U$ when $z$ is uniform. The DSD-from-LPN direction is right: a uniform $G$ gives a uniformly random basis of the annihilator, and $H(Gs+\varepsilon)=H\varepsilon$.

**Advantage formula.** Markov gives $\Pr_U(\log_2T\ge f/2)\le2^{-f/2}$. The tail bound $\mathbb E_P[\log_2T;\log_2T\ge\tau]\le2^m\tau2^{-\tau}$ uses $P\le2^mU$ pointwise and the fact that $\log_2t/t$ decreases for $t\ge e$. The condition $\tau/(8m)\le1/4$ holds for $m\ge6$, so $m\ge8$ is safe. Conditioning on full rank costs at most $2^{-m}$ per probability, on each side. **Correct.** The corollary actually holds for $f=c\log_2n$ with any fixed $c>2$. The constant 3 is safe.

**Is "valid against independent uniform answers" the right notion?** Yes, as a hypothesis. It is weaker than validity against all local models, because $U$ is itself local. So the theorem as stated is the stronger one, and it covers every genuinely valid score. Two additions are worth making.

1. **Tests, not only scores.** A test that rejects $U$ with false-alarm probability $\alpha$ and has power $1-\beta$ under $P$ gives, by the same simulation, a DSD distinguisher with advantage at least $1-\beta-\alpha-2^{2-m}$. Stating this covers referees who report p-values rather than e-values.
2. **Many runs.** For $R$ independent runs, each with fresh questions, a hybrid argument loses a factor $R$. The conclusion survives for polynomial $R$.

**Trapdoor loophole.** The argument is right. An exact (statistically uniform) sampler of $H$ together with a decoding trapdoor would give public-key encryption from rate-1/2, constant-noise DSD: public key $H$, encrypt 0 as $H\varepsilon$ and 1 as uniform, amplify by repetition. The requirement that the sampler be *statistical* is essential, not technical. The local guarantee holds against unbounded local models, so a merely pseudorandom code would let them exploit the structure, as in Result C. A historical parallel is worth adding: Shepherd and Bremner's IQP test, [arXiv:0809.0847](https://arxiv.org/abs/0809.0847) (abstract opened), is a private-coin, hidden-code protocol in which the verifier holds the secret. Kahanamoku-Meyer, [arXiv:1912.05547](https://arxiv.org/abs/1912.05547) (abstract opened), showed that a classical prover can extract the secret. There the hardness is on the prover's side, not the referee's, but it shows that hidden-code samplers are fragile.

**Scope.** B concerns one question law. Theorem A shows that the gap is not intrinsic to the rate. The note says both, correctly.

**B′.** Correct. $T=(1+2^mr(\hat\varepsilon))/7\le T_r$ pointwise, and the weight bound gives the stated expected log.

## 5. Result C

Correct as proved in Section 2. **But the results table overstates it.** The table says the local bound needs "that neither player's own question reveals any part of $M$". What is proved is weaker: if some $K\subseteq M$ can be computed from *both* questions, the players reduce the game to $m-\dim K$ bits. Whether revealing $K$ to one player only can raise the local value is not addressed. *Fix:* "that no part of $M$ can be computed from both questions."

## 6. Fixes requested (none changes a constant)

1. Results table, row A: change "PROVED here (new product lemma, unrefereed)" to "PROVED; checked line by line by one referee (REVIEW.md); numerical checks only at sizes where the final bound is vacuous".
2. Results table, row C: replace "neither player's own question" as in §5.
3. A1 proof: spell out the conditional laws and the source of the $(d^2-1)^{|U|}$ and $(d+1)^{|S\setminus U|}$ factors (§2.5).
4. A3: state that the induction is on (3V) (§2.2).
5. A4: add the one-line justification of $g_r\le1$ (§2.3).
6. §1 and §4.4: define "public coin" as resamplability of any revealed generator coins (§4). Add the test (p-value) version and the many-runs remark.
7. §6 "Checks" says ZKGG was not opened and the formula was not re-derived. Both have now been done (§2.1). Update the text.
8. A side observation for §3.3: A0's per-block constant is 7, and A's is $C_b<6$. So the parallel version is not only stronger in scope but slightly better in rate. Each covers a different class: A0 covers adaptive local models with memory between blocks, A covers models that see every block's questions at once.

## 7. Priority search (short, 27 December 2026)

Sources opened at the abstract or the stated place:

* **Bankston**, arXiv:2212.09933. Definitions 7, 8 and 10, Proposition 2, and the open question at the end of §6 ("Is there a better way to bound $Val_{loc}(Z_{n/2})$?"). A1 answers a parallel-repetition version of that question for products of the half-overlap game.
* **ZKGG**, arXiv:1609.08172 (abstract): the structure behind the fourth-moment formula.
* **Computationally bounded devices, not referees.** Barooti, Gheorghiu, Głuch and Renou, *Nonlocality under Computational Assumptions*, [arXiv:2303.02080](https://arxiv.org/abs/2303.02080): the local parties are polynomial-time and LWE is assumed. Kahanamoku-Meyer et al., [arXiv:2104.00687](https://arxiv.org/abs/2104.00687) (already in PRIOR.md), and Merkulov–Arnon, [arXiv:2510.08423](https://arxiv.org/abs/2510.08423): computational Bell tests that bound the prover. All three bound the devices. B bounds the referee, with the local models unbounded.
* **"Information present but computationally inaccessible", in quantum settings.** Arnon, Brakerski and Vidick, *Computational Entanglement Theory*, [arXiv:2310.02783](https://arxiv.org/abs/2310.02783): gaps between computational and information-theoretic entanglement cost and distillable entanglement, and pseudo-entangled states. Gheorghiu and Hoban, *On estimating the entropy of shallow circuit outputs*, [arXiv:2002.12814](https://arxiv.org/abs/2002.12814): LWE-hardness of estimating entropy. Gheorghiu, *Pseudoentanglement in constant depth*, [arXiv:2605.31448](https://arxiv.org/abs/2605.31448) (v2, Oct 2026): entanglement entropy across a cut is hard to estimate under Dense-Sparse LPN. Gollakota and Liang, [arXiv:2102.05174](https://arxiv.org/abs/2102.05174): learning stabiliser states from noisy classical examples is at least as hard as LPN. **Theorem B belongs to this family.** It is the Bell-evidence member, and its proof is closest in spirit to Gollakota–Liang, since a noisy stabiliser syndrome is LPN in disguise. PRIOR.md does not cite this family. It should.
* **Verification cost of quantum-advantage tests.** Hangleiter, Kliesch, Eisert and Gogolin, [arXiv:1812.01023](https://arxiv.org/abs/1812.01023): non-interactive certification of flat sampling distributions needs exponentially many samples. That is a sample bound, not a time bound, so it does not overlap B. Shepherd–Bremner and Kahanamoku-Meyer: see §4. Yamakawa and Zhandry, [arXiv:2204.02063](https://arxiv.org/abs/2204.02063): efficiently verifiable advantage built from codes, relative to a random oracle. Not a Bell test.
* **Blocked or parallel Bell tests.** Searches for parallel repetition of Pauli or stabiliser games with tight constants, and for concatenated or blocked Bell tests with logarithmic blocks, found general parallel-repetition work (Raz/Holenstein-type, anchoring, Dinur–Steurer, already in PRIOR.md) and single-copy stabiliser-game bounds (arXiv:2512.16654, seen only as a search snippet, not opened). Nothing gave a per-copy constant for the half-overlap game.

**Originality assessment.** I found no earlier example of (1) a product version of F01 Lemma 4 or of the half-overlap bound with a constant per block, or (2) an LPN reduction for the referee of a Bell test. Both are natural. The tools are standard: tensorised moments, Efron–Stein with a spectral gap per coordinate, and planted-problem reductions. Specialists in parallel repetition would see A1 as a tidy special case with good constants. Specialists in computational entanglement would see B as an expected member of a known family. "Logarithmic blocks keep the rate" is standard coding thinking, and its sequential form A0 is routine. **None of this meets the project's breakthrough bar.** A and B together could support a short note on efficient scoring for collective Bell tests. That note should credit the computational-entanglement literature above.

**Not covered.** No Zenodo or GitHub search, no citation-graph pass, and the ZKGG body was not opened (the abstract plus my exact numerics stand in for it).

## Reproducibility

My scripts are in the session scratch folder `/tmp/claude-0/s/167247724229/scratchpad/ref/` (not in the repo): `fourth.py` (ZKGG formula and A2), `a3.py`, `bankston.py`, `val.py` and `heur2.py` (game values), `es.py` (Efron–Stein and assembly checks), `cpsat.py`, `chsh.py`. Each runs in under five minutes on one core. The lead should copy them into `code/` if they are wanted permanently.

## What remains open

* **Exact two-block value at $b=2$.** Is $\omega(G^{\otimes2})=(8/9)^2$? The heuristic says yes, but no certificate exists. A symmetry-reduced exact search, using the Clifford symmetry of the game, could settle it. A strict excess would show that cross-block correlation helps at small sizes, even though A1 bounds its effect.
* **A non-vacuous test of A1.** The smallest case, $b=6$ and $k=2$, is out of reach of exhaustive search. A large structured heuristic search for strategies (stabiliser-code-based rules, for example) is the next best test.
* **Constant per block.** At $b=2$ the true factor per block over guessing is $16/9$. Is the true factor at large $b$ near 2 (guessing plus one consistent element), or near F01's $2+\sqrt{15}$? A better A4 constant would shrink the practical deficit in EFFICIENT §3.4.
* **Tests as well as scores in B**, and a referee model that formally allows inverse-samplable private coins (§4).
* **Does the gap need LPN?** A reduction from scoring to decoding at noise $p<p_c$ (B′) together with B makes efficient full-rate scoring of the F04 law equivalent to efficient decoding of random rate-1/2 codes. Whether some other question law with the full local guarantee forces the same equivalence is the "second-order gap" question in EFFICIENT, and it is untouched here.
