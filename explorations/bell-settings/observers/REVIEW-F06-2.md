# Second referee report on Foundations 06: the corrections only

27 December 2026. AI-assisted, no specialist review. One fresh referee.

Subject: the changes to [papers/foundations/foundations-06/joint.tex](../../../papers/foundations/foundations-06/joint.tex) in the commit "Foundations 06: apply referee corrections", made in response to [REVIEW-F06.md](REVIEW-F06.md). I checked only the changed passages. I did not re-referee the rest of the paper. Line numbers refer to `joint.tex` after that commit. I edited no file other than this one.

## Summary

- **Lemma 4(c) and the Hölder step (lines 166 and 178) are correct.** I derived the new moment from the tail bound myself and checked the Hölder exponents. A Monte Carlo check agrees.
- All eleven required corrections of REVIEW-F06 and most of its optional ones have been made, and they say what their sources say, with five small exceptions listed under "Required fixes". None of them touches a proof.
- The six new references [16] to [21] are real. Their titles, authors and arXiv numbers are right. One author order is wrong in the body text (line 293), and one description ([21] on line 312) says slightly less than the paper shows.
- Nothing here meets the project's bar for a step forward in physics. The corrections make a sound narrow result more accurately described.

## 1. Lemma 4(c) and the Hölder step

**Setting.** In JOINT.md (line 104) and the paper, $V=\sum_i\mu_iu_i$. Given $\vec\jmath$, the $u_i$ are independent and uniform on the sphere, because the marginal density of $u$ on $V_j$ is $d^{-1}\operatorname{tr}M_u^2=1$. The $\mu_i$ are fixed by $j_i$ and $\lambda$.

**The tail bound (unchanged, re-checked).** $\Pr(|V|\le r)\le\mathbb E e^{1/2-|V|^2/2r^2}$, and the Gaussian Fourier formula with $\mathbb Ee^{i\mu\xi\cdot u}=\operatorname{sinc}(\mu|\xi|)$ gives $Cr^3\int\prod_i|\operatorname{sinc}(\mu_i|\xi|)|\,d\xi$. Keeping $m\ge4$ normal factors with $\mu_i\ge\alpha$: for $\alpha|\xi|\le1$ each factor is at most $e^{-\alpha^2\xi^2/6}$ (using $|\operatorname{sinc}y|\le e^{-y^2/6}$ for $y\le1$ and $\operatorname{sinc}1=0.841<e^{-1/6}=0.846$ otherwise); for $\alpha|\xi|>1$ it is at most $\min(e^{-1/6},1/\alpha|\xi|)$. The integral is at most $C(m\alpha^2)^{-3/2}+Ce^{-(m-4)/6}\alpha^{-3}\le C(Mh)^{-3/2}\le Cn^{-3/2}$, since $n\le3hM$. Four factors are needed: with three, $\int k^2\operatorname{sinc}^3k\,dk$ diverges and the density of $V$ at the origin is unbounded.

**The new moment.** For $0<p<3$,
$$\mathbb E[|V|^{-p}\mid\vec\jmath]=\int_0^\infty\Pr(|V|<t^{-1/p})\,dt\le t_0+Cn^{-3/2}\int_{t_0}^\infty t^{-3/p}dt .$$
With $t_0=n^{-p/2}$ the second term is $\frac{Cp}{3-p}n^{-3/2}n^{(3-p)/2}$, so $\mathbb E[|V|^{-p}\mid\vec\jmath]\le(1+\frac{Cp}{3-p})n^{-p/2}$. At $p=5/2$ this is $(1+5C)n^{-5/4}$, and at $p=2$ it is $(1+2C)/n$. **Both moments in the new Lemma 4(c) are correct.**

**Hölder (line 178).** Conditionally on $\vec\jmath$, with exponents $5$ and $5/4$ ($\frac15+\frac45=1$),
$$\mathbb E[\kappa^2|V|^{-2}\mid\vec\jmath]\le\mathbb E[\kappa^{10}\mid\vec\jmath]^{1/5}\,\mathbb E[|V|^{-5/2}\mid\vec\jmath]^{4/5}\le\big(C\sqrt ne^{-c_1M}\big)^2\big(Cn^{-5/4}\big)^{4/5}=Ce^{-2c_1M}$$
on $\mathcal L$, by (b) and (c). Hölder needs no independence of $\kappa$ and $V$. Integrating over $\mathcal L$ gives the stated bound, and Markov gives $\Pr(\kappa>|V|/4,\mathcal L)\le16Ce^{-2c_1M}$. **Correct.**

**Numerical check** (scratch code, not in the repository). $M\in\{4,6,8,10\}$ groups, $h\in\{100,1000\}$, $\mu_i=\sqrt h\times U(0.5,1.5)$, $10^5$ samples of uniform $u_i$, and $\kappa$ found by exhaustive search over signs. $n^{5/4}\mathbb E|V|^{-5/2}$ stayed between 2.9 and 7.8 and $n\,\mathbb E|V|^{-2}$ between 1.8 and 3.4, with no trend in $h$. Monte Carlo is noisy here because $\mathbb E|V|^{-5}$ is infinite. $\Pr(|V|\le0.1\sqrt n)/10^{-3}$ was between 0.5 and 1.7. $\mathbb E[\kappa^2/|V|^2]$ fell from 0.35 at $M=4$ to 0.031 at $M=10$ and was always below the Hölder product (1.05 to 0.08). This is a check of the scaling, not of the constants.

**Minor, optional.** The proof of (c) (line 176) ends at the tail bound. JOINT.md adds "Integrate the tail for the negative moments". The paper's "so" in the statement carries this. Adding JOINT.md's five words would help a reader.

**Renamings.** $c_0,C_0\to c_8,C_8$ in Lemma 4 (lines 168–176) and $K\to\Lambda$ for the Step 1 kernel (line 101) are applied consistently. I found no leftover $c_0$ or $C_0$ in Step 5 and no clash with other constants ($C_7$ is the only neighbour).

## 2. Verdict per changed passage

| Line(s) | Change | Verdict |
|---|---|---|
| 50 | Abstract: "when $s/n^{1/4}\to\infty$"; depth bounds "without feedback and with few clean ancillas", "a related mechanism" | Correct. Style: "and below it" now has no clear antecedent; "and for $s\le0.05\,n^{1/4}$" would be clearer (optional). |
| 52 | Tagline on checking | **Gap.** See fix 1. |
| 56 | CRITICAL.md window $0.288$ to $0.55$, "not independently refereed" | Correct. CRITICAL.md (Status) says the bounds are the referee's, re-read and recomputed by the author, and that no third party has refereed them. |
| 60 | "not PPT across any partition into blocks below a fixed fraction"; Bierhorst "for a general class of scenarios"; all operations ideal | Correct. |
| 89 | Constants not evaluated, no finite-size prediction | Correct. |
| 92, 312 | Becker–Datta–Lami–Rouzé as "related", "in our reading", unitary inversion, "the mathematics was already known" | Correct; matches REVIEW-F06 §3. |
| 101 | $K\to\Lambda$ | Correct. |
| 121, 349 | Subag et al.: Theorem 1 is the contraction limit; exact identity from §§2–3 | Correct; matches REVIEW-F06 §3. |
| 166, 178 | $|V|^{-5/2}$ moment; Hölder with 5 and 5/4 | **Correct** (section 1). |
| 168–176 | $c_0,C_0\to c_8,C_8$ | Correct. |
| 203, 205 | $L^1$ distance; remark attributed to the second route's referee, "not checked by anyone else" | Mathematics correct. **Gap** in the status clause: see fix 2. |
| 219 | "the second referee recomputed only $m=2,3$" | Correct (REVIEW-F06 §2; REVIEW-FRACTION). |
| 245 | "above $0.0883\,p_m$" | Correct ($0.08837$). |
| 249, 253 | "Two to four blocks", "not certified", $0.074$ "uncertified limit-model value for one family" | Correct (REVIEW-BLIND line 99: "These figures are not certified"). |
| 269 | Section 6 status: rewrites re-read by a second referee, T5–T7 not re-read | Correct; matches SHALLOW.md Status and REVIEW-SHALLOW-2. |
| 281 | "no clean ancillas or only as few as Theorem 7 allows" | Correct; Theorem 7 states $o(\sqrt M)$ and $o(\sqrt n/2^{10d})$. |
| 283 | "related but not the same … the reversal of Step 2, which only Theorem 6 uses (through Theorem 1)" | **Gap.** See fix 3. |
| 287 | Feedback: combined circuit described but not written out; resources stated; "if it works as described" | Correct; matches SHALLOW.md and REVIEW-F06 required 9. |
| 289 | Lemma S: Alice's questions $x,z$; Bob's arbitrary | Correct; matches SHALLOW.md line 266. |
| 293 | Magic-square remark; brief search; [16]–[18] | Mathematics and descriptions correct. **Wrong** author order: see fix 4. |
| 300 | $0.39\,N^{-1}[\dots]$ against 10, about 0.04 of the bound | Correct (JOINT.md; REVIEW-JOINT found 0.043). |
| 312 | Multi-copy Bell works [19]–[21] | **Gap** for [21]: see fix 5. [19], [20] fair. |
| 314 | Drop "matching sufficiency"; Lemma S search pointer | Correct. |
| 317–327 | Section 9 list | Mostly correct. **Gaps**: fixes 1 and 2, and see "Status sentence" below. |
| 335 | Open question on constants | Fine. |
| 371–381 | References [16]–[21] | Real and correctly cited (section 3). |

## 3. The new references (arXiv abstract pages opened on 27 December 2026)

- **[16] Gatto Lamas and Chitambar, arXiv:2208.04731.** Title and authors correct. I also read the PDF text. Theorem 1: "Every Clifford $k$-network correlation is $k$-network local." The paper restricts to correlations without inputs, by Fritz's construction (p. 2). On p. 4 it says Gottesman–Knill needs "communication of global information", so "a completely new classical model is needed". It uses the magic square to break the theorem for mixed stabiliser states. The paper's description on line 293 is fair.
- **[17] Howard and Vala, arXiv:1112.1516.** Correct. The abstract says that "a bipartite two-qubit system based on Ising anyons cannot exhibit non-locality … when only topologically protected stabilizer operations are performed". Line 293 is fair.
- **[18] Tessier, Caves, Deutsch, Bacon and Eastin, quant-ph/0503047.** The bibliography entry is correct, including the author order. The abstract gives a local model with communication for all products of Paulis on an $n$-qubit GHZ state, using $n-2$ bits, shown optimal. Line 293 is fair, but it gives the authors as "Tessier, Caves, Deutsch, Eastin and Bacon" (SHALLOW.md line 278 has the same slip).
- **[19] Liang and Doherty, quant-ph/0604045.** Correct. The abstract shows that collective measurements on several copies can always enhance the Bell–CH violation of pure entangled states, and sometimes that of mixed states. "Joint measurement of several copies can raise a Bell violation" is fair.
- **[20] Barizien, Brunner, Donnadieu and Sekatski, arXiv:2612.24527** (submitted 15 December 2026). Correct. "All entangled states that are distillable exhibit multi-copy Bell nonlocality." Fair.
- **[21] Zhang, Wang and Chen, arXiv:2612.26335** (v1 16 December 2026). Correct, and the description of the main result is fair. But the abstract also proves that the number of copies needed can be arbitrarily large for a qubit and a qutrit, and grows as $\Theta(\log\log(1/\eta))$ for an erased isotropic state. That is a lower bound on how many copies a joint measurement must span. So line 312's "These works ask what joint measurements can do, not how large they must be" is not accurate for [21].

## Required fixes

1. **Line 52 (tagline).** "Other results have one referee or none besides their author" understates. Theorem 3 had two checkers (REVIEW-FRACTION and REVIEW-F06). Theorem 6 had two (REVIEW-SHALLOW and REVIEW-F06). The rewritten Section 6 passages had two. Write, for example, "other results have between none and two referees besides their author (Section 9)". Line 52 should also stay consistent with fix 2.
2. **Line 203 and line 320.** The $L^1$-to-relative-entropy remark "has not been checked by anyone else" / "has been checked by nobody else". REVIEW-F06 §2 did check it: "The bound itself is right: on $\{P>Q'\}$ use $r\ln r\le(r-1)(1+\ln r)$ and $P/Q'\le d/\epsilon$." Say instead "checked once more, by the referee of the condensed text". The README sentence on this remark should match.
3. **Line 283.** "The reversal of Step 2, which only Theorem 6 uses (through Theorem 1)." The first remark on entanglement between blocks (line 285) also uses Theorem 1 (SHALLOW.md result 8, "PROVED, given JOINT"; proof at SHALLOW.md line 289). Write "which in this section only Theorem 6 and the first remark on entanglement between blocks use (through Theorem 1)".
4. **Line 293.** The author order should be "Tessier, Caves, Deutsch, Bacon and Eastin", as in [18] and on arXiv.
5. **Line 312.** Qualify the last sentence on multi-copy works. For example: "These works ask what joint measurements can do. Zhang, Wang and Chen also show that the number of copies needed can grow without bound as the state gets noisier, a lower bound on joint-measurement size of a different kind (copies of a noisy state, not blocks of one collective state against a coarse readout)."

**Status sentence (line 327).** "The corrections … have not themselves been re-read" was true when written. After this report it should say that the corrections were re-read by a further referee (this report), who found the Lemma 4(c) moment and Hölder step correct and asked for fixes 1 to 5. Any edits made for fixes 1 to 5 will be unchecked again unless someone re-reads them, but they are wording only.

## Optional

- Line 176: add "Integrate the tail for the negative moments", as in JOINT.md.
- Line 50: replace "and below it" by "and for $s\le0.05\,n^{1/4}$".
- Line 321: "with its constants recomputed" means the corollary's constants. REVIEW-F06 compared the $c_m$ table with REVIEW-BLIND but did not recompute $4.6\cdot10^{-8}$ at $m=4$. "With the corollary's constants recomputed" would avoid a misreading of line 219.

## Can the corrected text be called "re-read by a second referee"?

Yes, for the corrections. Every changed passage of `joint.tex`, including the Lemma 4(c) moment and the Hölder step, has now been re-read by a referee other than the one who asked for it, with fixes 1 to 5 still to be applied. That referee only checked the changes. It did not re-read the whole paper.

## What remains open

- Nobody other than its author has checked the erfc two-halves bound (Proposition 2 of REVIEW-FRACTION), and nobody has re-read steps T5 to T7 of SHALLOW.md after the rewrite.
- The value $4.6\cdot10^{-8}$ for $m=4$ in Theorem 3 has been computed by one referee only.
- Theorem 1's constants have still not been evaluated, so it is unknown whether it says anything at $n\sim10^6$.
- Zhang, Wang and Chen's copy-number lower bound suggests a question: is there a common framework in which "how many copies" and "how large a block" are both lower bounds on the size of a joint measurement, and do the two kinds of bound ever imply each other?
