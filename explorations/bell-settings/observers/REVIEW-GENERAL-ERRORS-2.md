# Second referee: the passages rewritten after the first reviews of GENERAL and ERRORS

27 December 2026 · AI-assisted, no specialist review. A fresh agent refereed only the passages that were rewritten after [REVIEW-GENERAL](REVIEW-GENERAL.md) and [REVIEW-ERRORS](REVIEW-ERRORS.md) finished. I formed my view from the files and the git history before reading the two earlier reviews, and used those only to confirm which passages had changed. Line numbers refer to [GENERAL](GENERAL.md) and [ERRORS](ERRORS.md) as they stand in commit `9e1c68c` and `bf11101`.

## Summary

- **GENERAL.** All five rewritten passages are correct: the phase averaging in the $x,y$ test, the plateau proof, the two-halves step in Theorem 2, the corollary and its rewording. Two of them deserve one extra sentence each, for clarity, not for correctness.
- **ERRORS.** One gap. Theorem 1a claims *both* bounds of Theorem 1, but its proof only gives the first ($K\le\sqrt3/(p\sqrt n)$). The second bound is true, with a one-line fix given below. Everything else that was rewritten is correct: the information lemma with question-dependent $W$, Theorem 3(b) with rounding on the unbounded lattice, the added sentence in Theorem 4, the scope wording of Theorem 2, the new CHSH table and the million-pair table.
- **Prior work.** I could not open Momont–Verbeure–Zagrebnov 1997 or chapter 6 of Verbeure's 2011 book. The publisher's server returned 503 for both, and no open copy exists. What I could see, second hand, points to the same hypotheses as Broidioi–Momont–Verbeure 1995, which I did open. Those hypotheses exclude tracial product states at the $n^{1/4}$ scale. So the expected overlap with Theorems 1 and 2 is the algebraic identity already credited, but this is **not checked**.

Nothing here meets the project's bar for a step forward. This is a check of proofs.

## How I checked

I re-derived each step by hand. Where a number or an identity could be computed, I wrote my own short Python code, without reading the existing scripts first. The scripts are scratch files, not in the repository. Afterwards I ran [check_errors.py](check_errors.py), which passed. I did not run check_general.py.

| What | My method | Result |
|---|---|---|
| Phase average of $E_A(\alpha)$ in the $x,y$ test | Fourier double sum for the limiting Gaussian pair, 120 phases, $t=0.6,0.7,0.75$, $c=0,0.1$ | the average equals $F$ to 6 digits in every case; thresholds $0.052917$ and $\cos2t<0.20932$ reproduced |
| Theorem 2 without symmetry | $n$th power of the one-copy group commutator for a qutrit with $\rho_A=0.35\cdot1_2\oplus0.3$, $a=\sigma_x/2\oplus(-\tfrac12)$, $a'=\sigma_z\oplus0.3$ (centred), both orders | $0.13536$ against $e^{-2}=0.13534$ at $n=10^8$; both orders agree; $(2,1)$ gives $e^{-8}$ |
| Corollary table | dimension of $\{X:\exists$ Hermitian $Y$, $(X\otimes1-1\otimes Y)\rho_{AB}=0\}$ on the support of $\rho_A$, straight from the definition rather than from Lemma 0 | $4,1,1,4,2,5,1$, exactly the table; a partially entangled pure pair gives 2 |
| Theorem 1a | random unital channel: transpose identity, trace preservation of the transpose, singular values, Heisenberg image of $a\cdot\sigma$ | all as claimed |
| Theorem 3(b) | full $2^n$ matrices, $n=4,5$, Pauli noise $(0.03,0.02,0.05)$, $s=0.3$ | unbounded rounding gives exactly $\kappa\Pi$ (error $10^{-16}$), clipping does not (error $0.07$); $\tau|A+B|+\tau|A-B|$ equals $2\tau\sqrt{\kappa^2+g^2}$ to 10 digits |
| CHSH table in ERRORS | spin sectors, Bob's exact best response, phase $\pi/2$, $\alpha$ grid in steps of $0.05$ | $n=51$: $2.5974, 2.1608, 2.0108$; $n=101$: $2.5967, 2.1254, 2.00002$ at $p\sqrt n=0,0.1,0.2$. Same as the table |
| Million-pair table | by hand from Theorems 1, 2 and 3(a) | $5$, $12{,}011$ (12,055 with the $1.2/(np)$ term kept as the script does), $173{,}205$ |

## GENERAL

### (a1) Phase averaging in the $x,y$ test (line 154). Correct.

The anticommutation holds for every phase. With $[q,p]=i$, $e^{ik\sqrt\pi q}e^{il\sqrt\pi p}=(-1)^{kl}e^{il\sqrt\pi p}e^{ik\sqrt\pi q}$, which is $-1$ for odd $k,l$, so the phases $\alpha,\beta$ play no role. The normalisations check: $\mathrm{Var}\,q=(2/nr)(n/4)=1/(2r)$, and $\mathrm{Var}(q-q^T)=\tan(\pi/4-t)$. The same holds for $p$, because $\langle\sigma_y\otimes\sigma_y^T\rangle=\sin2t$. The detector adds variance $2c^2/r$ to $q$. Expanding $\mathrm{sign}\cos x=\sum_{k\ \rm odd}c_ke^{ikx}$ with $c_k=\tfrac2\pi(-1)^{(|k|-1)/2}/|k|$, the term $(k,l)$ of $E_A(\alpha)$ carries $e^{i(k+l)\alpha}\exp(-\tfrac\pi2\mathrm{Var}(kX+lY))$. This is nonzero for $k+l\ne0$, so the old step "summing Fourier modes gives $F$" really was missing. Averaging over $\alpha$ leaves $l=-k$ and gives exactly $F(\pi[\tfrac12\tan(\tfrac\pi4-t)+c^2/\cos2t])$. My code confirms this. The limit $\lim S_n(\alpha,\beta)=\sqrt2(E_A(\alpha)+E_B(\beta))$ holds for each fixed pair of phases, and the limit is continuous in the phases, so some fixed pair reaches at least the average. The Fejér step and the clipping step are unaffected by a phase shift.

### (a2) Plateau (line 174). Correct.

Lemma 1 applies, because for fixed $t<\pi/4$ neither $J_x$ nor $J_y$ commutes with $\rho_A$, and for a pure state that means neither is mirrored. It gives $H^2(P_x,P'_x)\le C(\sigma^2/n+e^{-\kappa s^2})\to0$, uniformly over Bob. $P_x\le MR_x$ holds because $R$ reproduces $P_x$ exactly when its guess is right. So $P,P'\le(2M/\varepsilon)Q''$. The step "$u\ln u$ uniformly continuous, so the difference tends to zero" is terse but right. Take a concave modulus $\omega$ for $u\ln u$ on $[0,2M/\varepsilon]$. Then
$$|D(P\Vert Q'')-D(P'\Vert Q'')|\le\int Q''\,\omega(|P-P'|/Q'')\le\omega\Big(\int|P-P'|\Big)\le\omega(2H),$$
by Jensen. The rest ($Q''\ge(1-\varepsilon)Q'$, more noise is local processing) is right. Uniformity over Bob carries the result over to the supremum over Bob.

### (a3) Two halves in Theorem 2 (line 105). Correct.

$D_++D_-=(9A-BAB)/8$ and $D_+-D_-=(9B-ABA)/8$ hold with $A^2=B^2=1$. I expanded the cubes. So $S=\tfrac12(S_a+S_{a'})$ with the stated $r$ and $u$. Mirroring reduces each correlator to $\mathrm{tr}\,\rho_A^{\otimes n}(\cdot)$, because $D_\pm$ are invariant under word reversal. Both halves use the same $t$ and the same $s$, so both have noise $d=ts\le0.1$ and the same $r=\sum_k|f_k|^2e^{-d^2k^2/2}$. In the limit $u_a\to\sum_{k,l}|f_k|^2e^{-d^2k^2/2}|f_l|^2e^{-2k^2l^2}$, and $u_{a'}$ is the same sum with $k,l$ exchanged. The group commutator in either order has zero mean logarithm, because $\rho_A$ is tracial on the algebra of $a,a'$. Its average is $1-\tfrac12k^2l^2t^4V+O(t^5)$ in both orders. My asymmetric qutrit example confirms this. Each half is therefore above $2.10$ in the liminf, and so is their mean. *Optional:* say that both halves share $t$ and $s$. That is what makes the two noise factors equal.

### (a4) Corollary (lines 115–120). Correct.

- The set of operators $X$ on $\mathrm{supp}\,\rho_A$ with $[X\otimes1,\rho_{AE}]=0$ is $B(P)\otimes1\cap\{\rho_{AE}\}'$, a unital $*$-algebra. So it is $\bigoplus_kM_{d_k}\otimes1_{m_k}$, and its commutant gives $\rho_{AE}=\bigoplus_kp_k(1_{d_k}/d_k)\otimes\sigma_k$.
- Two purifications of $\rho_{AE}$ differ by a partial isometry on the purifying system that is isometric on the support of Bob's state. So Bob can implement it without error.
- A mirrored $a$ commutes with $\rho_A$, hence with its support projection. So mirroring only concerns $PaP$, which lies in the algebra. "Mirrored" equals "in the algebra", as stated.
- *Converse.* It is right but skips a step. Suppose Bob reaches the block form by some channel $\Lambda$. He then predicts $a=\bigoplus a_k\otimes1$ perfectly by measuring $k$ and $a_k^T$ on his half of $\Phi_{d_k}$. Perfect prediction by any POVM $\{F_j\}$ already gives a Hermitian mirror. From $\langle\Pi_j\otimes F_{j'}\rangle=0$ for $j\ne j'$ one gets $(\Pi_j\otimes1)\psi=(1\otimes F_j)\psi$, so $b=\sum\lambda_jF_j$ works. Bob's channel leaves $\rho_A$ unchanged, so the clash in a block with $p_k>0$ gives $V>0$.
- *Reading of the first bullet.* On its own the first bullet always holds, with a single block, $d=1$. All the content is in the second bullet, which refers to "these blocks". This is logically fine, but worth one clause.

The **rewording** (line 122) is fair and correct. In the case where 30% of Alice's particles are lost and Bob is told, the algebra is $M_2\oplus\mathbb C$, of dimension 5. The vacuum block has $d=1$, the counts are of the form $\bigoplus a_k\otimes1$, and $V=0.7\cdot\tfrac14$. That matches ERRORS §5's $0.05((1-\ell)n)^{1/4}$. The referee's wording, "the partner of an exact maximally entangled state of dimension at least two", could be misread as requiring every block to have $d\ge2$, so the clarification is useful. The table at lines 126–134 is right. My definition-based computation reproduces every entry.

### Other rewritten sentences I read in passing

These are not in the list of passages, and I found nothing wrong.

- **Line 46.** Mean commutators of a mirrored question vanish because $\rho_A$ is tracial on it.
- **Line 109, the division.** Its scope statement is accurate.
- **Line 111.** A full-rank $\rho_{AB}$ has only trivial mirrors.
- **Line 9.** The flagged white-noise example has algebra dimension 1, so Theorem 1(3) applies.

## ERRORS

### (b1) Information lemma with question-dependent $W$ (lines 62–67). Correct.

Alice knows her question, so the local model can use $W_a$. The coupling in SPIN is per question, so each question's divergence is $I_a(X;Y\mid j,z)$ and $K$ is at most their average. It needs one set of perfect pairs common to all questions, as in Theorem 1, where a single replaced set $R$ can be used because every axis has rate $p$. That is implicit in the text and fine.

### (b2) Theorem 1a (lines 88–90). The first bound is correct. The second bound has a gap.

What is right:

- For a unital $\Lambda$ the transpose map is trace preserving, so it is a channel. Its Bloch matrix is $FT^TF$ with $F=\mathrm{diag}(1,-1,1)$, which has the same singular values.
- In the Heisenberg picture $a\cdot\sigma\mapsto\lambda_aa'\cdot\sigma$, with no identity part and $\lambda_a\le1-p$.
- The noisy count POVM is the sharp $a'$-count POVM followed by independent per-qubit flips. Splitting the flips into a stage at $p/2$ and a stage at $(1-\mu_a)/2$ is right. The second stage acts on the total alone. Alice's question-dependent post-processing is local processing.

Hence $K_{\rm unital}(s)\le K_{\rm unital}(0)\le K_{\rm dep}(\{a'\},0)\le\sqrt3/(p\sqrt n)$.

**The gap.** "Gaussian counter error is added last as before" does not give the second bound, $2\sqrt3\sqrt n/(s^2+pn)$. In Theorem 1 that bound comes from SPIN's $\sqrt{3n}/(12s^2\ln2)$ for the experiment *with* counter noise $s$. Here Alice's randomisation must act on the sharp total *before* the Gaussian is added. So the unital experiment at noise $s$ is not local processing of the depolarised one at noise $s$: the binomial thinning does not commute with adding $N$. REVIEW-ERRORS line 45 proposed only the first bound. "Both bounds" is the author's extension.

**Fix (the bound is true).** Move the whole unital channel to Bob: $(\Lambda\otimes1)\Phi^+=(1\otimes\Lambda^T)\Phi^+$, and $\Lambda^T$ is a channel because $\Lambda$ is unital. The noisy experiment is then local processing by Bob of the perfect one, so SPIN's bound $\sqrt{3n}/(12s^2\ln2)$ holds. Combine it with the first bound exactly as in Theorem 1.

**Minor.** "Act on either half … all the same". If channels act on both halves, the hypothesis should be on the combined channel $\Lambda_A\Lambda_B^T$ moved to Alice.

### (b3) Theorem 2 wording (lines 32, 47, 96). Correct.

It narrows the scope to exactly what the proof covers.

### (b4) Theorem 3(b), rounding on the unbounded lattice (lines 141–145). Correct.

Alice's noisy count lies on $\mathbb Z+n/2$, so unbounded rounding gives $\mathrm{round}(J'+N)=J'+\mathrm{round}(N)$. The parity effect is then $\Lambda^{*\otimes n}(\pm\sigma_z^{\otimes n})\cdot\mathbb E(-1)^{\mathrm{round}N}=\pm\kappa\Pi$ with exactly the stated $\kappa$. The lower bound $\sum_k(-1)^k\Pr_k\ge1-2\Pr(|N|\ge\tfrac12)$ is right. A fair coin at a zero count makes $g_n$ odd, so $\Pi g_n(J_x)\Pi=-g_n(J_x)$, and the formula for $S$ is exact for even $n$ too. This replaces the dropped "$O(n^{-1/2})$ tie" sentence correctly. The limit $g(\xi)=2\Phi(\xi(1-p_x)/\sqrt{1-(1-p_x)^2})-1$ follows from the conditional mean $(1-p_x)m$ and variance $n(1-(1-p_x)^2)/4$ of the flipped count. My full-matrix check confirms the exact $\kappa\Pi$, the failure of clipping, and the formula for $S$.

### (b5) Theorem 4, added sentence (line 183). Correct.

Given the list $R$, Bob can fully dephase his own halves in $R$. A dephased Bell pair is the same whichever side is dephased. So the conditional experiment is local processing of the perfect one, and SPIN's bound in nats, $\sqrt{3n}/(12s^2)$, applies. The claimed cost $0.43/L$ is generous: $e^{-\eta n/8}\sqrt{3n}\,\eta/12\le\sqrt3\max_x\sqrt xe^{-x/8}/12\approx0.175$.

### (b6) Other rewrites. Correct.

- **Line 209, coherent errors.** The sentence is a correct restriction of scope.
- **Line 195.** "We expect … not proved" is honest.
- **The CHSH table, lines 223–229.** My independent code reproduces it.
- **The million-pair table, lines 239–244.** It follows from the theorems as stated. The Theorem 2 row uses $\pi_d=\tfrac12$ and $np^2=145\ge1$. Its "PROVED as $n\to\infty$" caveat for Theorem 3(a) is apt.

## Verdict per passage

| File | Passage | Lines | Verdict |
|---|---|---|---|
| GENERAL | phase averaging in the $x,y$ test | 154 | correct |
| GENERAL | plateau proof | 172–174 | correct (terse Jensen step) |
| GENERAL | two halves in Theorem 2 | 105 | correct |
| GENERAL | corollary | 115–120 | correct (converse terse) |
| GENERAL | rewording and table | 122–134 | correct |
| ERRORS | information lemma, $W$ depends on question | 62–67 | correct |
| ERRORS | Theorem 1a, first bound | 88–90 | correct |
| ERRORS | Theorem 1a, second bound | 88–90 | **gap**, true with the fix above |
| ERRORS | Theorem 2 scope wording | 32, 47, 96 | correct |
| ERRORS | Theorem 3(b) unbounded rounding, coin at zero | 141–145 | correct |
| ERRORS | Theorem 4 rare-event sentence | 183 | correct |
| ERRORS | CHSH table and million-pair table | 221–246 | correct (NUMERICAL table reproduced) |

Nothing is wrong.

## Required corrections

**ERRORS**

1. **Line 90, end of the proof of Theorem 1a.** Replace "Gaussian counter error is added last as before." with: "This gives the first bound, since Gaussian error added afterwards is local processing. For the second, note that $\Lambda^T$ is a channel because $\Lambda$ is unital, so the whole noise can instead be moved to Bob. The noisy experiment is then local processing of the perfect one, SPIN's bound $\sqrt{3n}/(12s^2\ln2)$ holds, and the two combine as in Theorem 1."
2. **Line 88.** Add: "If channels act on both halves, $T$ is the matrix of the combined channel moved to Alice's side."
3. **Lines 3, 31, 263.** Update the status (below).

**GENERAL** (clarity only, recommended)

4. **Line 120.** After "Conversely, …" add: "Perfect prediction by any measurement of Bob's already gives a Hermitian mirror: from $\langle\Pi_j\otimes F_{j'}\rangle=0$ for $j\ne j'$ one gets $(\Pi_j\otimes1)\psi=(1\otimes F_j)\psi$."
5. **Line 117.** Add: "With a single block of $d=1$ the first condition always holds. The content is in the second."
6. **Line 174.** After "uniformly continuous" add: "take a concave modulus $\omega$; by Jensen the difference is at most $\omega(\int|P-P'|)\le\omega(2H)$".
7. **Lines 3, 115, 243–245.** Update the status (below).

## Prior work: Momont–Verbeure–Zagrebnov 1997 and Verbeure 2011

**What I could not open.**

- B. Momont, A. Verbeure and V. A. Zagrebnov, "Algebraic structure of quantum fluctuations", J. Stat. Phys. 89 (1997) 633–653, [doi:10.1007/BF02765539](https://doi.org/10.1007/BF02765539).
  - The bibliographic data were confirmed through OpenAlex.
  - The Springer article page and PDF returned 503.
  - OpenAlex lists no open copy, and Semantic Scholar says the publisher has withheld the abstract.
  - The zbMATH review is withheld for licence reasons.
  - No mp_arc or arXiv preprint was found.
  - A search-engine snippet attributed this text to the abstract: "on the basis of the existence of second and third moments of fluctuations, we prove a theorem about the Lie-algebraic structure of fluctuation operators", illustrated "in a model of the anharmonic crystal". I could not check it against the source.
- A. Verbeure, *Many-Body Boson Systems: Half a Century Later* (Springer, 2011), chapter 6, "Quantum Fluctuations and Bosonization", pp. 123–164, [doi:10.1007/978-0-85729-109-7_6](https://doi.org/10.1007/978-0-85729-109-7_6).
  - Springer returned 503, there is no open copy, and the Google Books quota was exhausted.
  - The zbMATH review of the book, read through the MaRDI portal, says only that the last part reviews non-commutative and quantum limit theorems.

**The closest text I could open.**

- [Requardt, arXiv:math-ph/0003012](https://arxiv.org/abs/math-ph/0003012), §4 "The Case of $L^2$-Clustering", Remark after Proposition 4.2, describing MVZ (his ref. [11]). In his words, MVZ treat a lattice system with "weaker-than-$L^1$-clustering", with "the additional input that the local algebras … form a finite-dimensional Lie-algebra". Scaling exponents are chosen "to render the auto-correlation functions finite and non-vanishing", and "the finiteness of the limit 3-point functions has to be imposed as an extra assumption". Under these assumptions there is a limit Lie algebra. This is a second-hand account.
- [Broidioi, Momont and Verbeure, mp_arc 95-36](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=95-36), J. Math. Phys. 36 (1995) 6746. I read the LaTeX source, §3 "Algebraic aspects".
  - It computes the finite-volume structure constants $c^l_{jk}(n)=c^l_{jk}|\Lambda_n|^{-(1/2+\delta_j+\delta_k-\delta_l)}$ and $c^0_{jk}(n)\propto|\Lambda_n|^{-(\delta_j+\delta_k)}\omega([L_j,L_k])$.
  - Its Lemma shows that if the fluctuations exist with $\delta_j+\delta_k<0$, then $\omega([L_j,L_k])=0$.
  - It names the case of zero exponent "scale invariance".
  - Its Reconstruction Theorem assumes that the characteristic function of the scaled fluctuations converges to a "non-trivial analytic function", which means finite variances at the chosen scale.
- [Kuperberg, arXiv:math-ph/0202035](https://arxiv.org/abs/math-ph/0202035). I checked Theorem 1, the tracial classical Gaussian limit of polynomials in $\sqrt N$-scaled sums, and the motivation before the proof of Lemma 7: $[\tilde A,\tilde B]=N^{-1/2}\widetilde{[A,B]}$, with "the typical eigenvalue … O(1)" because $[A,B]$ has mean zero.

**Overlap with GENERAL's Theorems 1 and 2, as far as can be seen.**

- **Theorem 2's algebra.** With $\delta_j=\delta_k=-\tfrac14$ (sums scaled by $n^{-1/4}$) and $\delta_l=0$, BMV §3 gives the scale-invariant case. There the commutator of the two scaled sums is the normal fluctuation of $[a,a']$, and the BMV Lemma forces the mean commutator to vanish. This matches GENERAL's hypothesis of zero mean commutators. It is a formal identity and must be credited, as [PAPER-SEARCH-2](PAPER-SEARCH-2.md) says.
- **Outside the BMV and MVZ hypotheses.** For tracial product states, $\mathrm{Var}(n^{-1/4}\sum a)\sim\sqrt n$ diverges. So BMV's assumption of a non-trivial analytic limit fails at this scale. As Requardt describes MVZ, MVZ's assumption that the auto-correlation functions are "finite and non-vanishing" fails in the same way. GENERAL's surviving quantity is the limit $e^{-2k^2l^2}$ of *group commutators*, while the scaled sums themselves have no limit law. Neither source, as far as I can see, has that, nor a second party, readout noise, mirrored or twin observables, or Lemma 1.
- **Theorem 1.** Part 1 is close to Kuperberg's Theorem 1 for one party. Parts 2 and 3 have no counterpart in any of these sources.

**What would change this view.** A section of MVZ or of Verbeure's chapter 6 that treats a degenerate case: fluctuations without a limit law but with convergent group commutators, or $n^{1/4}$-scaled sums for product or tracial states. Someone with Springer access should look at MVZ's main theorem and at ch. 6 before any paper claims that no earlier example was found. Until then the honest wording is: "MVZ 1997 and Verbeure 2011 ch. 6 not opened; second-hand accounts suggest their hypotheses exclude this case."

## Suggested status lines

**GENERAL, line 3:**
> D122 · Working proofs · 27 December 2026. AI-assisted, no specialist review. A first referee checked the main proofs. A second referee ([REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md)) checked every passage rewritten afterwards and found them correct. Two sentences were suggested for clarity.

**GENERAL, line 115:** "Corollary. PROVED from Theorems 1 and 2. First derived in REVIEW-GENERAL, rewritten here, checked in REVIEW-GENERAL-ERRORS-2." Checked label: ✍️ worked out again.

**GENERAL, Status, line 244:** "Refereed again: the phase averaging, the plateau proof, the two-halves step, the corollary and its rewording were checked by a second, fresh referee in REVIEW-GENERAL-ERRORS-2. All correct. Phase averaging, two halves and corollary: worked out again, with independent code. Plateau: read only."

**ERRORS, line 3:**
> Working proof · 27 December 2026 · AI-assisted, no specialist review. A first referee checked Theorems 1 to 4. A second referee ([REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md)) checked the steps rewritten afterwards. All are correct except the second bound of Theorem 1a, whose proof had a gap that is fixed by moving the noise to Bob.

**ERRORS, table line 31:** "**1a.** … PROVED here. First bound worked out again by two readers. Second bound: proof corrected after the second referee, not yet rechecked" (until correction 1 is applied and read).

**ERRORS, line 263:** replace with "Theorem 1a, Theorem 3(b) and the sentence added to Theorem 4 were checked by a second referee. Theorem 1a's second bound needed the fix in correction 1."

Correction 1 changes a proof. Under the house rules, the corrected sentence is unchecked again until someone else reads it.

## What remains open

- Open MVZ 1997 and Verbeure 2011 ch. 6 with library access. Does either treat a case where the scaled sums have no limit law but the group commutators converge, or the $n^{1/4}$ scale for tracial product states? If so, Theorem 2's limit becomes KNOWN in substance.
- Can BMV's reconstruction theorem be extended to a generating functional that vanishes off the centre? That would give GENERAL's $n^{1/4}$ structure a proper algebraic home: a non-regular representation with a random Gaussian centre.
- Theorem 1a covers only the smallest noise on any axis. Could the same move-the-noise argument give a product rule for unital channels with all axes?
