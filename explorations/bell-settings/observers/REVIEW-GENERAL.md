# Referee report on GENERAL.md

27 December 2026 · AI-assisted, no specialist review. The referee did not take part in writing [GENERAL](GENERAL.md). Every proof was re-derived line by line. The numerics below are our own code, not `check_general.py`.

**Verdict.** The two main theorems are correct. We tried to break them with flagged, lost, dephased and partly mirrored pairs and could not. One headline sentence is wrong as written, one consequence is overstated, and two short arguments are missing. All four have easy fixes, given below. No result has to be withdrawn.

The mirrored-question condition is a **known** notion under other names. We found no earlier example of the classification built on it.

## Must fix

1. **"The commutator of the *parts* of Alice's observables that Bob can predict perfectly" is FALSE.** A question must be mirrored *as a whole*. Example: with probability $1-\eta$ the pair is perfect, with probability $\eta$ it is replaced by white noise, and Bob holds the flag. On the good branch both spin questions are perfectly predictable and do not commute. Yet neither whole question is mirrored, and $K\to0$ for every $s\to\infty$, by Theorem 1(3) and independently by Theorem 1 of [ERRORS](ERRORS.md). The theorem gets this right. The summary sentence does not. Say: "the commutators of those of Alice's questions that Bob can predict perfectly".
2. **"A fixed imperfection in each pair, however small, removes the fourth-root window" is too broad.** It is proved for isotropic noise, and for any $\rho_{AB}$ of full rank. It is false for imperfections Bob can identify and undo. Known Pauli errors, and Alice's particles lost with Bob told, leave the questions mirrored and keep $n^{1/4}$ (ERRORS, section 5). The same slip is in "any counts on noisy pairs" in the scope list. Write "isotropic pairs".
3. **The opening is confusing.** "An upper bound in one case and FALSE in another" should read: the commutator size always gives a valid *upper bound* on the critical growth, but that bound is often not attained.
4. **"Complete division" needs its quantifiers.** It is about growth rates, for a fixed state and a fixed finite question list. It also needs a question law that keeps a fixed weight on the two non-commuting mirrored questions, or $K$ is trivially small. It does not settle $s=Cn^{1/4}$ with large $C$.

## Statement by statement

| Statement | Verdict |
|---|---|
| Lemma 0 | **Correct. KNOWN in substance**, see below |
| Step 1: Hellinger to relative entropy, reference model $R$ | **Correct**, including continuous outputs and every Bob |
| Step 2 and inequality (1) | **Correct** |
| Theorem 1(1) | **Correct.** Expected from known work at the $\sqrt n$ scale |
| Lemma 1 | **Correct** |
| Theorem 1(2), 1(3), uniform over Bob | **Correct** |
| Theorem 2, mixed states included | **Correct**, with one sentence to add |
| Complete division | **Correct** once the quantifiers above are added |
| Finite-size bound, all axes; constant $1/4$ | **Correct** |
| $x,y$ lower bound with $F$ | **Correct**, one gap, easily closed |
| Plateau for $1\ll s\ll\sqrt n$ | **True**, but Lemma 1 alone does not give it |
| $x,z$ bound $(1-r)/(4r^2s^2\ln2)$ and the parity test | **Correct** |
| Crossover | **Correct**, with very slow convergence |
| Binning table | **NUMERICAL**, broadly reproduced by a second code |

## What was checked

**Lemma 0.** Both directions hold, including when $\rho_A$ is not of full rank. If $a$ commutes with $\rho_{AE}$ it maps the support to itself, so $b$ is well defined there.

**Step 1.** $R$ guesses the question with probability $1/M$ and then runs the real experiment. So $P_x\le MR_x$ as measures, for discrete or continuous outputs, and for any Bob. Both derivatives in the pointwise inequality are right. The ratio bound is $\Lambda=M/\eta^2$, as used.

**Step 2.** Later couplings touch neither pointer $x$ nor Bob. Applying the earlier couplings after $U_x$ also leaves the true law alone. In the telescoping sum each cross term is exactly $|1-\langle v\rangle|^2$ in size. We tested (1) on 20,000 random cases without a failure.

**Lemma 1.** $W_\zeta$ acts on $A$ and $E$ after the coupling. It touches neither the pointer nor Bob, so the joint law read by Alice and Bob is exactly unchanged. The operator $e^{i\zeta\lambda}$ acts on the pointer alone and shifts it. A suitable $g$ always exists: $g=i[\rho_{AE},a_x]/\|[\rho_{AE},a_x]\|_2^2$. For $s$ bounded, or $\sigma\gg\sqrt n$, the bound is true but empty, since $H^2\le2$ always. That is harmless: the proof uses it only with $s\to\infty$ and $\sigma=\delta\sqrt n$.

*Direct test.* We computed the fidelity of the two classical-quantum records, which bounds $H^2$ for every measurement by Bob at once. Pure pairs, $r=0.8$, counts along $x$, noise 2 against 4:

| $n$ | 20 | 40 | 80 | 120 |
|---|---|---|---|---|
| $2-2F$ | 0.116 | 0.076 | 0.042 | 0.028 |

This falls like $1/n$. For $r=0$, where $x$ is mirrored, it stays at $0.2111$ for $n=20,40,80$.

**Step 4.** The order of operators is right. The two moves for an unmirrored question are $U_xU_uU_c\to U_uU_xU_c\to U_uU_cU_x$. The first needs only that $U_c$ preserves $\rho_A$. The second needs $\langle u_c^\dagger a_xu_c\rangle=\langle a_x\rangle$, which is exact for the same reason. The bound $Cp_x^2|p_c|$ holds for all $p_x$, not only small ones: the second derivative of $\langle e^{ipa}e^{-ipa'}\rangle$ is linear in $a-a'$. $\rho_A$ is tracial on the algebra of the mirrored questions, so $\langle\ell\rangle=0$ is exact. We checked the exponents on a five-level Alice with random blocks:

| Cost $\lvert1-\langle v\rangle\rvert$ | Predicted power | Measured slope |
|---|---|---|
| mirrored through mirrored | $p^4$ | 3.997 |
| unmirrored through unmirrored | $p^3$ | 3.03 |
| unmirrored through mirrored, in $p_x$ | 2 | 2.005 |
| the same, in $p_c$ | 1 | 1.04 |

The limits are in the right order. For each fixed $\delta$, take $n\to\infty$, then $\delta\to0$.

*Free improvement.* The mean commutator vanishes by itself if either question is mirrored. So the hypothesis is only needed between two *unmirrored* questions.

*Warning to add.* $C$ blows up as a question comes close to being mirrored. It scales like $1/\|[\rho_{AE},a_x]\|_2^2$, about $1/\epsilon$ for a small error rate $\epsilon$. So "however small" is a statement about $n\to\infty$ at fixed $\epsilon$. This fits ERRORS, where the change happens near $\epsilon\sim n^{-1/2}$.

**Theorem 2.** Reversal of order is handled correctly. $D_\pm$ is a sum of words that reversal only permutes, so Bob's version satisfies $\tilde D_\pm\psi=D_\pm\psi$. Its norm is at most one, since it is the same cubic of two sharp sign observables, and $(1\pm\tilde D)/2$ are legal effects for mixed $\rho_{AB}$ too. The variance is positive: if $\alpha a+\beta a'$ were constant on the support, then $a$ and $a'$ would commute there and $V=0$. **Add:** SPIN used a symmetry between its two axes. Here there is none, so state that $S=\frac12(S_a+S_{a'})$ with $S_a=(9r_a-u_a)/4$, and that each half obeys the bound.

**Plateau.** Closeness in $H$ does not by itself carry over to an infimum of relative entropies. Add this. Let $P,P'$ be the laws at noise $s<\sigma$ and let $Q'$ be nearly optimal for $P'$. Use $Q''=(1-\varepsilon)Q'+\frac\varepsilon2(R+R')$. Both laws are at most $(2M/\varepsilon)Q''$. On ratios bounded by a constant, $u\ln u$ is uniformly continuous, so $D(P\Vert Q'')-D(P'\Vert Q'')\to0$ as $H\to0$ at fixed $\varepsilon$. Then let $\varepsilon\to0$. More noise never raises $K$, which gives the other direction.

**The $x,y$ test.** The modes with $k+l\ne0$ do not vanish in the limit, because the limiting $q$ has finite variance. "Summing Fourier modes gives $F$" therefore skips a step. The fix is to add a phase $\alpha$ to each bin rule, at both sites. The two sign observables still anticommute. Averaging over the phase kills every mode with $k+l\neq0$ and leaves exactly $F$, so some phase does at least as well. (With zero phase we evaluated the double sum for 49 values of $r$ and eight noise levels. It never fell below $F$.) We confirm the thresholds $0.05292$ and $0.2093$. The cut-off argument is right.

**The $x,z$ bound.** The second moment is $\xi(1+\xi)/(1-\xi)^2=(1-r)/2r^2$, and truncation only lowers it. The coupling of $z$ to $j$ leaves Bob untouched because $j$ and $J_z$ commute. We confirm $2.141$ at $s=0$, $2.0946$ at $s=0.2$, and survival to $s=0.241$ for $t=0.3$.

**Constant $1/4$.** Correct. The cost on the rare blocks is at most about $1/r^2$, so it is bounded.

**Crossover.** The algebra is right, including $\Phi^2+\Sigma^2=4$ and the factor $0.432$. Convergence is slow and should be flagged. SPIN's cubic at $s=0$, by spin blocks:

| $\sqrt n\cos2t$ | $n=301$ | $n=1201$ | $n=2401$ | limit |
|---|---|---|---|---|
| 0 | 2.219 | 2.222 | 2.226 | 2.228 |
| 1 | 2.103 | 2.147 | 2.159 | 2.241 |
| 3 | 1.847 | 1.978 | 2.028 | 2.288 |

At the largest noise allowed the same test is still below 2.03 at $n=1201$. It gives 1.987 and 1.945 in the last two rows. The imperfect mirroring dies away only like a small power of $n$. With Bob's best response the score there is about 2.3. Also, $s=0.05\,n^{1/4}$ is less than one count until $n=160{,}000$, so finite-size tables at that noise partly show the lattice. For perfect pairs at that noise the cubic gave 2.111 at $n=1201$ and 2.092 at $n=4801$. The second is just below the limiting 2.10, which is a statement about large $n$ only. We stopped the other $n=4801$ runs early. In the $x,z$ part the text omits a cost $n^2/s^8$. It is harmless.

**Binning table.** A separate alternating search gave $2.213,2.079$ at $\cos2t=0.2$, $2.106,2.026$ at $0.3$ and $2.0005,2.0000$ at $0.5$ (no noise, then $s^2=0.0225\,nr$). The file has $2.211,2.096$; $2.114,2.029$; $2.0011,2.0000$. Both searches find local optima, so read the entries as lower values.

**Run time.** `check_general.py` passed. It took 2.4 minutes on the shared machine, not 12 seconds.

## Attempts at a counterexample

We computed the space of Alice's observables commuting with $\rho_{AE}$ directly. Dimension 1 means only constants are mirrored. Dimension 4 means every qubit observable is.

| State | Dimension | GENERAL then says | ERRORS says |
|---|---|---|---|
| Perfect pairs | 4 | $n^{1/4}$ | $n^{1/4}$ |
| Isotropic, visibility 0.99 | 1 | no window | no window |
| 1% replaced by noise, Bob told which | 1 | no window | no window |
| Pauli error on 30%, Bob told which | 4 | $n^{1/4}$ | harmless |
| $z$ dephasing, Bob told or not | 2 (only $z$) | no window | $s\lesssim\eta^{-1/2}$ |
| 30% of Alice's particles lost, Bob told | 5 (all spin counts included) | $n^{1/4}$ | $n^{1/4}$ |
| The same, Bob not told | 1 | no window | no window |

There is no contradiction. A perfect counter on dephased pairs still violates through parity at $s=0$. That is outside Theorem 1, which needs $s\to\infty$. A flag held only by the environment is the same as no flag. A flag held only by Alice does not help, because her readout is a fixed sum.

## The cleanest true headline

The mirrored condition has a structural meaning that the file misses. It turns the classification into a statement about entanglement.

**Corollary (PROVED here from Theorems 1 and 2, not refereed).** Let all mean commutators vanish. Take a fixed finite list of additive questions, asked with fixed positive weights. Exactly one of these holds.

* **Fourth-root window.** Bob can, without error, turn his half of each pair into the partner of an exact maximally entangled state of dimension at least two, with the block known to him, on which two of the questions Alice may ask act as observables that he can predict perfectly and that do not commute. Then a CHSH violation survives at $s=c\,n^{1/4}$, and all evidence is gone once $s\gg n^{1/4}$.
* **No window.** Otherwise all evidence vanishes for every $s\to\infty$, however slowly.

*Proof.* The observables on the support of $\rho_A$ that commute with $\rho_{AE}$ form a $*$-algebra. In a suitable basis it is $\bigoplus_kM_{d_k}\otimes1$. So $\rho_{AE}=\bigoplus_kp_k\,(1_{d_k}/d_k)\otimes\sigma_k$. Its purification is, up to an isometry on Bob's side, $\sum_k\sqrt{p_k}\,|\Phi_{d_k}\rangle|\sigma_k\rangle$, with $k$ and the second half of $\Phi_{d_k}$ in Bob's hands. Mirrored questions act as $\bigoplus_ka_k\otimes1$. Two of them fail to commute exactly when they do so in some block, which forces $d_k\ge2$. Apply Theorems 1 and 2. ∎

In plain words: *when nothing is polarised, a noisy total can show quantum behaviour at a growing noise level only if each pair holds perfect entanglement that Bob can extract without error and that Alice's questions actually probe. Any leak of a question's answer to the environment, however small, ends it for large enough $n$.*

The upper bounds are also stronger than stated. One measurement on Alice's side, made before the question, reproduces what any Bob sees. So they are local *hidden state* models. They rule out steering of Bob by Alice, not only Bell violations.

## Originality

Searched on 27 December 2026: web search (12 queries), the arXiv interface (9 queries), Zenodo (3), GitHub (1). We read the relevant passages of the papers below, and used [PRIOR](PRIOR.md) for the earlier searches. The interfaces are weak on wording, so a paper with other vocabulary could be missed. We did not follow citation lists.

| Ingredient | Status | Closest source |
|---|---|---|
| Mirrored observables, $(a-b)\rho=0$ | **KNOWN** as "twin observables" | [Herbut and Damnjanović, quant-ph/0004085](https://arxiv.org/abs/quant-ph/0004085): (2) is the same equation, for mixed states. They note that a full-rank $\rho$ has only trivial twins |
| Which mixed states have them | **KNOWN** for two qubits with maximally mixed halves | [Herbut, quant-ph/0106038](https://arxiv.org/abs/quant-ph/0106038), Theorem 1: only mixtures of two Bell states |
| Equal outcomes as $X\psi=Y\psi$, extended to functions | **KNOWN** | [Ozawa, quant-ph/0310072](https://arxiv.org/abs/quant-ph/0310072), Theorems 1 to 4 |
| Lemma 0 and the algebra | **KNOWN in substance** | [Bény, Kempf and Kribs, 0705.1574](https://arxiv.org/abs/0705.1574), Corollary 6 and the discussion after Theorem 9: the information kept by one output is the set of observables commuting with the range of the other output's dual map. Ours is the version for a fixed state |
| Local hidden states as joint measurability | **KNOWN** | [Uola, Budroni, Gühne and Pellonpää, 1507.08633](https://arxiv.org/abs/1507.08633), Theorems 1 and 2 |
| Classical behaviour above $\sqrt n$ | **Largely KNOWN** | [Poulin, quant-ph/0403212](https://arxiv.org/abs/quant-ph/0403212): averages read much more coarsely than $1/\sqrt N$ disturb product states little and give consistent histories |
| Mean commutator controls the $\sqrt n$ scale | **KNOWN** | Fluctuation algebra, reviewed in [Benatti, Carollo and Floreanini, 1708.02752](https://arxiv.org/abs/1708.02752) (see PRIOR, R4) |
| Gentle Gaussian measurement of additive fluctuations | **KNOWN**, different question | [Fujikura and Shimizu, 1508.00221](https://arxiv.org/abs/1508.00221) |
| Unmirrored questions blurred at no cost, and the division into $n^{1/4}$ or nothing | **No earlier example found** | |
| $x,z$ counts on partly entangled pairs need only constant noise | **No earlier example found** | |

The comparison with [Gallego and Dakić](https://arxiv.org/abs/2104.03988) is fair. They write that it is "far from clear" whether the independent-pair value equals $1/2$, and that zero is not ruled out. That is a question about two coarse parties, and it stays open.

Lemma 1 has the flavour of quantum Darwinism, where records in the environment make some properties classical. We found no source there with a noise scale or a Bell statement. Do not claim a link beyond the analogy.

**How much it matters.** This is a tidy, exact classification that people working on macroscopic nonlocality, steering or joint measurability could use. The new step is Lemma 1 combined with the exact mean in Step 4. It is not a breakthrough. It concerns one readout of independent pairs, in the limit $n\to\infty$.

## Weakest points

* It is asymptotic and gives no explicit constants. Near-perfect pairs behave like perfect ones up to a size growing with their quality.
* The case with a nonzero mean commutator has only an upper bound and examples.
* The corollary, the plateau argument and the phase fix above are ours. They need a second reader before they go into a paper.

## What remains open

* With a nonzero mean commutator, which mixed states keep a violation at $s=c\sqrt n$? This is the missing row of the classification.
* Is the constant in Lemma 1 set by the quantum Fisher information that Alice's system and the environment hold about the kick? For small $\epsilon$ that would tie the classification to the $\epsilon\sim n^{-1/2}$ law in ERRORS, with explicit constants.
* At $s=0$ parity can survive in states with no window. Is there an equally clean condition for a perfect counter?
* Does the division hold for steering in the other direction, or when both sides only count?
