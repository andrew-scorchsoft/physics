# Cold read of "The price of a conspiracy" (Foundations 01)

Referee: an AI agent with no part in the work, 26 December 2026. I judged the paper from `conspiracy.tex` alone. I did not read `PROOF.md` or the earlier referee reports. No human specialist has checked this review.

## Verdict

**Accept after corrections. I found no fatal error.** Theorems 1, 3, 8, 9, 11 and 12, Lemmas 4 and 10 and Corollaries 5, 6 and 7 are right as far as I can tell, and every printed constant I recomputed holds except one rough threshold (M5).

Four things must be fixed:

1. The "settles" claim about van Dam, Gill and Grünwald is too strong. Their preferred measure needs uncorrelated settings, and the game here doesn't have them.
2. The comparison with Araújo, Hirsch and Quintino leaves out that paper's much better proved figure.
3. The rate results are far weaker than the paper's own Lemma 4 allows. Combined with Bankston's Proposition 2 it gives half a bit per pair, not a third. Open question 1 is misleading because of this.
4. Horodecki and Murta's theorem is cited by the wrong number, and their closest definition isn't credited.

## Must fix

### F1. "Settles" is true for only one of their three definitions
*Abstract, result 1; section 3, "What it means".*

Van Dam, Gill and Grünwald define three strengths: uniform, uncorrelated and correlated settings. They say that the uncorrelated one is "the 'right' one", and that "whenever we speak of 'statistical strength' without further qualification" they mean it (section IV-B, after Fact 1). The regularised measure in section VI-D is "the limit for k → ∞, of the strength of the best experiment based on k copies", so by their convention it means uncorrelated settings. (Conjectures 1 and 2 in the same section say "allowing correlated setting distributions" when they want that.)

Theorem 8 takes the supremum over all distributions, and the game that proves it has strongly correlated settings: Bob's coset is Alice's times a structured `z`. The upper bound carries over to the uncorrelated version. The lower bound doesn't. The paper admits correlated settings for the Clifford game but never for this one.

Everything else matches: finite but unlimited settings, relative entropy, best local model, joint measurements, division by the number of copies.

**Fix, abstract:** replace the last sentence of result 1 with
> This gives, for pure states, the value of a limit that van Dam, Gill and Grünwald described in 2003, if the two settings may be correlated. For independent settings, the case they preferred, we have only the upper bound.

**Fix, "What it means":** replace "For pure states it does." with
> For pure states it does, if the settings may be correlated. Our game needs that, as the Clifford game does. They regarded independent settings as the right choice, and there the question is still open.

Add to the open questions: "Is the limit still $S$ if the two settings must be independent?" Where the evidence is defined, say that $E_\mu$ is their strength *for a given* $\mu$.

### F2. The comparison leaves out the best proved figure in 2005.13418
*Section 2, "How it compares".*

67,683,296 is quoted correctly (their eq. 46), but it isn't the best thing they prove. Section 4.2 shows that a Khot–Vishnoi game with local dimension 2^577079 (eq. 53) reaches 10^-5 with quantum success at least 0.999. That is **577,079 pairs**, over 100 times fewer. They say themselves that it is "much smaller". They also say that it needs entangled measurements on a gigantic system. Setting 56 against 67 million alone looks like picking the weakest rival.

"They conjecture" is also a little strong. They write: "If indeed no new strategies appear, it would be true that … a mere 113 parallel repetitions … would be enough."

**Fix:** 
> For a classical chance of $10^{-5}$ they prove that 67,683,296 pairs are enough with parallel CHSH games, and 577,079 with a Khot–Vishnoi game, which needs a joint measurement on all the pairs. They note that 113 parallel magic squares, 226 pairs, would do if no better classical strategy exists than the ones they found. … The CHSH figure leaves some room for noise and ours doesn't.

It would also help to say that 98 noiseless magic squares played *one after another* (196 pairs) already reach 10^-5. The gain here is from 196 to 56, not from millions.

### F3. Corollary 6 is right, but a short argument squares it, and it changes the paper's story
*Corollary 6, Theorem 3, "How it compares", open question 1.*

Bankston's Proposition 2 says that the graph of sets containing a fixed `w`, joined when their distance is n/2, has spectral ratio exactly 2^(-n/2). Use it directly on the half-overlap game:

- The win chance is the average over (x,y) of 2^(-n/2) Σ_{P∈x∩y} s^A_x(P) s^B_y(P). The term P=I gives 2^(-n/2).
- For fixed P≠I, (x,y) is a uniform edge of that graph. So the average of s^A_x(P)s^B_y(P) is at most |ψ_A(P)ψ_B(P)| + 2^(-n/2) √(1-ψ_A²) √(1-ψ_B²).
- Average over P and use Corollary 5 **with N=n**. Nothing is lost by conditioning on M'.

This gives

> value ≤ 2^(-n/2) + (1-2^(-n/2)) [ε_n + 2^(-n/2)(1-ε_n)] < **5.9 · 2^(-n/2)**,

against the printed 8·2^(-n/4). The same step works for the game of Theorem 3, using the second eigenvalue ν(n,m) of "pick M inside x, then y above M". It comes out close to 2·2^(m-n). I computed it exactly from the dual polar scheme.

| pairs | printed, best m | with the spectral step |
|---|---|---|
| 20 | 4.80 bits | 7.25 bits |
| 30 | 8.13 | 12.25 |
| 60 | 18.13 | 27.25 |
| pairs needed for 10^-5 | 56 | 39 |

With 1% errors and 99% success, about 82 pairs replace 170. The limit is **half a bit per pair**, about 6 times the magic square and 11 times CHSH.

So open question 1, "If ε_N falls like 2^-N, the Clifford game gives half a bit per pair, not a third", points the wrong way. Half a bit follows from Lemma 4 as it stands. My search also suggests that ε_N does *not* fall like 2^-N. The best rules I found score 0.751, 0.521, 0.364 and 0.256 at N=3 to 6, a ratio near 2^(-1/2) each time. The found μ is 0.43, 0.47, 0.50 and 0.51 of the bound √15 d^(-3/2). Lemma 4 may have the right power.

**Fix:** the best choice is to replace Corollary 6 and Theorem 3's rate with this argument, credit Bankston's Proposition 2 for the eigenvalue, and get a fresh referee, because nobody but me has checked it. The least that would do is to keep the printed statements and:
- add after Corollary 6: "Using Bankston's Proposition 2 in place of the conditioning should give $5.9\cdot2^{-n/2}$; we have not had this refereed";
- replace open question 1 with: "How consistent can a rule in Lemma 4 really be? The best rules found up to six qubits fall like $2^{-N/2}$, the rate we prove, at about half its size."

### F4. Horodecki and Murta: wrong theorem, and missing credit
*Theorem 2 heading; Status box; open question 3.*

In arXiv 1407.6999, Theorem 3 is about *hidden* nonlocality R_H, after filtering. The statement for ordinary Bell tests is **Theorem 2**, R(ρ) ≤ T^∞(ρ) ≤ E_r(ρ). The number is the same in their supplement.

Their Definition 1, the "asymptotic relative entropy of nonlocality", is the paper's lim P(ρ^⊗N)/N with LOCC allowed beforehand. It takes the supremum over all p(x,y), correlated ones included. It is a closer match to what Theorem 8 computes than the 2003 definition, and the paper doesn't say so.

**Fix:** cite "Thm 2". After Theorem 8 add:
> Horodecki and Murta [hm, Def. 1] define the same limit with LOCC preparation allowed first, and bound it by $E_R$. So for pure states their asymptotic relative entropy of nonlocality is exactly $S$.

## Minor

- **M1. Where Corollary 6 is empty.** The proof says "For n<8 the claim is empty". It is empty for every n ≤ 12: 8·2^(-n/4) is 2 at n=8, 1.41 at n=10 and exactly 1 at n=12. The first useful case is n=14 (0.71). Fix: "The claim is empty for $n\le12$."
- **M2. Two different epsilons.** After Corollary 6, "$\frac14(1-\varepsilon_n)$" sits beside "$\frac14-\epsilon^n$ for some $\epsilon<1$". The first is a function, the second a constant to a power. Write Bankston's constant as $c$ and say so. Add that his Theorem 2 is for even n, and that Corollary 5 covers odd n too.
- **M3. "At a rate that paper leaves open"** (abstract). Bankston proves an exponential rate and doesn't work out its base. Better: "exponentially rarely, at a rate that paper doesn't work out".
- **M4. Table 1 uses the better of two runs.** Rauch is pair 1 (pair 2 gave 7.0×10^-13). Handsteiner is run 2 (run 1 gave 1.78×10^-13). The 1 in 1,024 guarantee is for a test chosen in advance. Add "pair 1" and "run 2" to the notes, and "Both cosmic papers report a second, weaker run."
- **M5. "Until D is about 15,000".** With the printed m, q and η, I get positive evidence from D = 12,390 on (`check_thm9.py`). Say "about 12,400", or explain the difference.
- **M6. Reference [ren]** leaves out the fifth author, Antonio Acín.
- **M7. Credit for 0.046 bits.** Hall and Branciard quote it from Hall (Phys. Rev. A 84, 022102, 2011) and Friedman et al. (Phys. Rev. A 99, 012121, 2019). Say "they quote" or cite those.
- **M8. The checks list** doesn't say that Corollary 6 and the paragraph after it were unchecked when written. Add who checked them. This review did.
- **M9. A known exact value.** At n=2 the half-overlap game is the doily game in Lau's paper, whose classical value is exactly 8/9 (his Theorem 3.5). My search gives 0.8889. It is worth a sentence, since it links two of the paper's references.
- **M10. Theorem 8, S=0.** The proof starts "Let S>0". Add "For S=0 both sides are 0."

## What I checked, and how

**Corollary 6 against Bankston (arXiv 2212.09933v4, read in full).**
- *Same game:* yes. Definition 15 asks pairs with d(x,y)=n/2, uniformly (stated for the first game in the series, and used in Proposition 12). Definition 7 sets d = n − dim(x∩y), so the overlap has exactly n/2 independent products. Players win if their answers are consistent on all common measurements.
- *Conditioning:* right. Given M, x/M and y/M are independent random maximal sets on n/2 qubits. They meet trivially with probability ∏(1+2^-i)^-1, whose limit is 0.41942. Each pair with overlap n/2 comes from one M, so the conditional law is uniform.
- *Constants:* right. ω(n,n/2)·2^(n/4)/0.419 is largest at n=8, where it is 7.12, so 7.6 and 8 are safe.
- *Theorem 2:* m_w(1−m_w) = (1−ψ²)/4 exactly, so the ¼(1−ε_n) line is right. Cval is an average over w, as the paper says.
- *Quotes:* "the limiting factor" and "a better way to bound" are both there (sections 5 and 6) and used in context. Lemma 4 there is the general parallel repetition theorem. Definition 20 and Theorem 5 are the m=1 game, so the credit is fair.

**Proofs, rederived line by line from the text.**
- *Lemma 4:* the fourth moment has trace 1. All five bullets are right, and they add up to exactly 14μ² + μ/(d+1)².
- *Theorem 3 and Corollaries 5 and 7:* right. The error pattern is fixed before P is drawn, so Cauchy–Schwarz still applies.
- *Theorem 9:* the shift identity and formula (2) are right. The level-k inequality is used inside its range (level at most 2 ln d, density 1/d). The three ranges and the count of J give the printed exponent. The quantum bound is right.
- *Lemma 10:* every constant holds, including 50 (I get 49.7).
- *Theorem 8:* the referee's hidden choices are fine. Given the settings, they are independent of the answers in both the quantum and the local model, so data processing applies. Failed types and leftover blocks only lower w. The upper bound needs no block argument, because it comes from Theorem 2 on the whole state. The abstract matches what is proved, apart from F1.
- *Theorems 1, 11 and 12:* right. Table 1's 43, 76, 82 and 330 are reproduced.

**Comparison numbers, recomputed with my own code** (`check_bounds.py`). 56 pairs; 170 pairs with t=5; 8.9 bits against 2.5; 18.1 bits and 3.57×10^-6 at 60 pairs; 2.78 bits for 60 CHSH tests; (√66/9)^113 = 9.4×10^-6, and 112 is not enough; Lau 0.0875 bits per pair; ratios 3.9 and 7.2. All agree. The magic-square line is a fair ceiling, because evidence can't more than add up over copies.

**Attempts to break it** (`search.c`, results in `search_results.txt`).
- Lemma 4: local search over one state per basis at N=1 to 6, up to 4,922,775 bases. Nothing beats the bound. At N=6 the best was 0.256 against a limit of 0.50.
- Half-overlap game: best classical values found are 0.889 (n=2) and 0.651 (n=4). One rule scores 0.369 at n=6. Corollary 6 says nothing at these sizes, so **these runs can't test it**. They are consistent with the sharper bound in F3, which is 0.617 at n=6.

**References.** I opened the arXiv page of all 17 arXiv entries. Titles match. Authors match except for M6.

## What I did not check

- Storz et al., O'Donnell's book, and the fourth-moment formula beyond its trace. (The paper's own `verify` and `clifford` outputs report a direct check up to three qubits.)
- The 0.22 and 0.80 figures "with better parameters": I read the script that makes them but didn't rewrite it.
- The claim that Lau's is the best perfect game in print, beyond one web search.
- Anything about faults inside circuits, or the layout of the PDF.
- F3 is my own argument. It is checked by computer only in its eigenvalues (n up to 60) and needs its own referee.

## Files

`check_bounds.py` and `.txt`, `check_thm9.py` and `.txt`, `search.c`, `search_results.txt`, all in this folder.
