# Referee report on Foundations 06 (`joint.tex`)

27 December 2026. AI-assisted, no specialist review. One fresh referee. Subject: [papers/foundations/foundations-06/joint.tex](../../../papers/foundations/foundations-06/joint.tex), checked against [JOINT.md](JOINT.md), [JOINT-BLIND.md](JOINT-BLIND.md), [JOINT-NUMBERS.md](JOINT-NUMBERS.md), [SHALLOW.md](SHALLOW.md), [CRITICAL.md](CRITICAL.md), [REVIEW-BLIND.md](REVIEW-BLIND.md) and [REVIEW-FRACTION.md](REVIEW-FRACTION.md) (the last two are where Theorem 3, Proposition 4 and the two-halves bound actually come from), and against Foundations 05 and [SPIN.md](../counts/SPIN.md).

I re-derived the proof of Theorem 1 in JOINT.md line by line before opening REVIEW-JOINT.md. I then read REVIEW-JOINT.md only to find out what fixes F1 to F8 asked for. I did not edit the paper or any other file. Line numbers refer to `joint.tex` as it stood on 27 December 2026.

## Summary

- **Theorem 1 is correct.** I found no error in JOINT.md's proof, and the fixes F1 to F8 are all right. The condensed proof in the paper follows JOINT.md closely. It has one real gap: Lemma 4(c) as condensed (line 166) drops the moment $\mathbb E[|V|^{-5/2}\mid\vec\jmath]\le Cn^{-5/4}$, which the Hölder step on line 178 needs.
- **Theorem 3, its corollary, Proposition 4, Proposition 5, Lemma S, Theorem 6 and the two remarks on entanglement between blocks** check out. I re-derived them or recomputed their constants.
- **The status statements need fixing.** The tagline says every proof had one independent referee. That is false for several items. The paper misdescribes what in SHALLOW.md is unrefereed. Lemma S is stated so that it reads as if $x,z$ were Bob's questions.
- **The abstract overstates the depth bounds.** They need "and few ancillas" as well as "without feedback".
- **Prior work** is described fairly on the whole. Becker–Datta–Lami–Rouzé use a unitary phase-space inversion, not a partial transpose. The paper should keep JOINT.md's "in our reading". The paper uses no "first", "new" or "novel" wording. It says plainly, twice, that nothing here is device-independent.
- Nothing in the paper meets the project's bar for a step forward in physics. It is a sound, narrow result in quantum foundations.

## 1. Theorem 1, step by step

**Reductions and setting.** The transpose trick $\Pr(m,b)=2^{-n}\operatorname{tr}(\Pi^a_mE_b)$ is standard. PPT of $F_b$ across every union of blocks is equivalent to PPT of $E_b=F_b^T$, since $E_b^{T_S}=F_b^{T_{S^c}}$. The [SPIN](../counts/SPIN.md) bound $K\le\sqrt{3n}/(12s^2\ln2)$ is quoted correctly (line 70). It settles $n\le n_0$ and $k\ge n/C$, because the bracket in (1) is bounded below there. Monotonicity in $s$ is correct.

**Step 0.** Greedy merging gives sizes in $[h,3h)$. Tracing out multiplicity spaces keeps PPT because the total-spin projectors are real in the product basis and partial trace commutes with partial transposition. I checked (J1): the multiplicity formula and $\binom{\nu}{\nu/2}\le2^\nu/\sqrt\nu$. I checked (J2): $\Pr(|J_z|\ge j/2\mid j)\ge1/3$, Hoeffding, and $\mathbb Ee^{j^2/4\nu}\le1+6=7$.

**Step 1.** $\int M_u^2du=I$. The averaged projector commutes with $J_a$, so the kernel is doubly stochastic. The cost formula $\sum_c\|[J_c,M_z]\|_2^2=\sum_m(M_{m+1}-M_m)^2(j-m)(j+m+1)$ and the bound $\frac{2j}3\tanh(\lambda/4)\le\lambda j/6$ are right. I also checked numerically, at a fixed random axis $a$ with quadrature over $u$: the ratio of cost to $\lambda j/6$ was 0.68, 0.87 and 0.33 at $(j,\lambda)=(3,0.7),(5,1),(2.5,0.3)$, and $\int M_u^2du=I$ held to $4\times10^{-14}$.

**Step 2.** All three properties of $\Theta_S$ hold: positivity of $\Theta_S(E_b)$ from PPT, $\operatorname{tr}XY=\operatorname{tr}\Theta_S(X)\Theta_S(Y)$ for partial transposes, and $\Theta_S(AXA)=\Theta_S(A)\Theta_S(X)\Theta_S(A)$ for product $A$. $\Theta_S(M_{\vec u})=M_{\vec v}$ because $\Theta(J)=-J$. Spectral projections of $\sum_ia\cdot J^i$ go to those of $\sum_i\eta_ia\cdot J^i$, since $\Theta_S$ acts factor by factor on a sum of commuting local terms. $\omega=\bigotimes\rho_{v_i}$. I re-derived the moments (2): the identity $X\cdot X=\bar\nu^2+j+2\mu\nu$, the double-commutator term $+2\mu^2$, the pairing bound using $\|C\|_F\le\operatorname{tr}C$ for the Gram matrix, and $27+32=59$.

**Step 3.** Lemma 1: I solved the recursion symbolically. Both $\alpha^n_l$ and $\alpha^D_l$ satisfy it exactly (sympy residual 0). I also checked numerically, from $D=J^+\otimes1-1\otimes J^-$ for $(j_+,j_-)=(2,\frac32),(3,1),(\frac12,\frac52),(2,2)$, that $J\cdot D=qN$ to $2\times10^{-15}$ and that $\alpha^D_l$ matches the formula to $5\times10^{-15}$.

Lemma 2: the decomposition of $R_a$, the bound $|c(t)-c(\kappa)|\le\frac4{3N}|t^2-\kappa^2|$ (both cases), and the identity for $\kappa^2[G_a-(a\cdot\hat\kappa)(\hat\kappa\cdot n)]$ all check. Writing $q=\vec\kappa\cdot n+n\cdot\delta$ as an operator neatly avoids a factor $|q|$. The off-diagonal band of $n_a$ has norm at most $\|n_a\|$, by averaging $U_\theta n_aU_\theta^\dagger e^{ik\theta}$; the text uses this silently. The total constant is $7.35m_4+9.33\kappa m_2+\dots\le10[\dots]$.

The kicks (3) are exact, including $\sum_{cd}(t_cn_d-\delta_{cd}t\cdot n)^2=t^2+(t\cdot n)^2$. Lemma 3 (Plancherel, Duhamel, Cauchy–Schwarz before the sum over $b$) is right. I re-derived (4) from Lemma 2, (3) and (2), including the assignment of powers of $N$ and $\theta$.

**Step 4.** $|T_{\rm lin}|^2=N^2-\kappa^2+(\vec\kappa\cdot n)^2$, and so $|T-T_{\rm lin}|\le|q^2-(\vec\kappa\cdot n)^2|/(\sqrt3N)$. That is F8, and it is right. In fact $\|f^2\psi\|\le m_4$, because the two extra terms are $\sum_cn_c\epsilon_{cde}n_e\delta_d\psi$ and $n\cdot(\vec\kappa\times n)\psi$, and both vanish. The stated $m_4+m_2+\kappa$ is merely loose.

Isotropy holds for the marginal law of the reading, which is computed in $\omega$. The marginal is all that matters, because only $T_0$ is shared. Gluing is correct: $(\varrho,L)$ has exactly its old-picture law, $\hat T$ is independent of $(\varrho,L)$, and $L$ has the law of the total spin of $n$ maximally mixed qubits for every partition. The factor $2/(\sqrt3N)$ on line 158 must stay $2/(\sqrt3N)$, because $L$ may be small; F8 rightly changed only the length estimate. The local model's joint law of $(T_0,b)$ never uses $a$. Both "two quantities" bounds check, including $N\ge L+1$ and the operator inequality $P_{L<x}\le\mathbf1(e\cdot J<x)$.

**Step 5.** Lemma 4: I checked every probability bound: $(7e^{-3})^M$, $2^{-M}$, the Chernoff step with $\beta=1/16$, $\int_0^1e^{-4t^2}dt=0.441\le\sqrt\pi/4$ and $e^{0.4}\sqrt\pi/4=0.661\le0.67$, the low and high parts of $\Psi$, the choice of $R$, and (c). The order of constants (F5) works; none of $c_0,C_0,\theta_0,c_1,c_2,c_6,M_0$ depends on $A$. Assembling: all nine terms and their comparison with $z\varepsilon_M$ are right. The Hölder step uses exponents 5 and 5/4, so it needs $\mathbb E[|V|^{-5/2}\mid\vec\jmath]\le Cn^{-5/4}$. JOINT.md states this in Lemma 4(c). **The paper's Lemma 4(c) (line 166) states only the $|V|^{-2}$ moment**, so the condensed line 178 does not follow as written.

**Steps 6 and 7.** I re-derived Lemma 5, including $r\ln r-r+1\le(2+(\ln r)_+)(v-1)^2$. The reference model uses SPIN's coupling, in which $z$ is drawn given $(j,m)$ only, so given $(j,z)$, $m+j$ is binomial. $\int P^2/R$ is jointly convex. I checked the Gaussian identity numerically to 14 digits; the stated bound is loose by a factor 2 in the exponent. The sub-Gaussian bound gives $2/\sqrt3$. The side-bound constant is $\log_2(2/\sqrt3)=0.2075$. Both cases of Step 7 and the final $\varepsilon\ln(e/\varepsilon)$ estimate are right.

**Consequences 1 to 4** are correct. In Consequence 2, $\min(c_0^2,1)$ correctly handles $c_0>1$ through monotonicity.

### Fixes F1 to F8 (nobody had re-read them)

| Fix | Where in JOINT.md | Applied? | Right? |
|---|---|---|---|
| F1 | line 85 | Yes | Yes. The cost bound holds for each fixed $a$. Paper line 101 matches. |
| F2 | lines 102, 124, 168 | Yes | Yes. $\eta$ and $-\eta$ always tie. $j_\mp=0$ when $S$ is empty or full. $c(0)=0$, so $\hat\kappa$ is irrelevant. |
| F3 | line 199 | Yes | Yes. The supremum sits outside the sum over $b$. Paper line 147 matches. |
| F4 | line 230 | Yes | Yes, and it is essential: only "conditionally independent given $\varrho$" makes $(\varrho,L)$ keep its old-picture law. Paper line 158 matches. |
| F5 | line 248 | Yes | Yes (checked above). Paper line 168 matches. |
| F6 | line 319 | Yes | Yes. $n^{-1/6}\ln n$ peaks at $6/e=2.21$ at $n=e^6$, so $\varepsilon$ can exceed $e$. Paper line 196 says "$\varepsilon\le1$ for the $n,n/k$ in play". |
| F7 | line 30 | Yes | Yes. Paper line 85 has $n_1(\delta,c_0)$. |
| F8 | line 214 | Yes | Yes for the length estimate. Line 228 correctly keeps $2/(\sqrt3N)$. |

I also read the two passages added at the same time and never re-read. The "noise is essential" remark (JOINT.md line 34) is correct. The prior-work section is fair; for the Becker–Datta–Lami–Rouzé point, see section 3.

## 2. Other results and numerical claims against their sources

**Theorem 2** (lines 201–205) matches JOINT-BLIND Theorem 1: product effects, partition fixed per question, $L^1$ error. I did not re-derive the sketch. It has one independent referee (REVIEW-BLIND). The last sentence of the sketch, about turning total variation into relative entropy, comes from REVIEW-BLIND ("a small addition"), written by that referee and not checked by anyone else. The source states it for $\|P-Q\|_1\le\epsilon$, that is $L^1$ distance, not total variation. With total variation $\epsilon$ the constant doubles. The bound itself is right: on $\{P>Q'\}$ use $r\ln r\le(r-1)(1+\ln r)$ and $P/Q'\le d/\epsilon$.

**Theorem 3 and its corollary** (lines 209–245) match REVIEW-BLIND's Theorem 2′ with REVIEW-FRACTION's wording fix ("for every $\epsilon>0$"). I recomputed the constants:

- gain $0.25-\frac94\beta\sqrt{0.02}=0.08837$, cost $2.2858c$, ratio $0.01933$;
- the interval bound $0.7979\,m^{-1/2}e^{-m/2-1-1/2m}$, the simplex bound, and $(m-1)!\le e^{2-m}m^{m-1/2}$;
- $\ln(0.0193p_m)\ge-\frac12m\ln m-6m$, with margins 2.8, 5.5, 8.0, 18 and 37 at $m=2,3,4,8,16$;
- $T(h)\le1-4/\pi$ and $\sum_{k\ge3\,\rm odd}k^{-2}=\pi^2/8-1$, so $u<0$;
- $r\ge1-\beta\Sigma$, the error variances $\hbar_i^2/(2k_i)\le k_i/2$, and the assembly.

Line 245 says the gain "is $0.0884\,p_m$". It is $0.08837\,p_m$; the source says "above 0.0883". This is trivial but rounds a lower bound upwards. The table of $c_m$ (line 219) matches REVIEW-BLIND. REVIEW-FRACTION confirmed only $m=2,3$.

**Convergence paragraph** (line 247): the numbers 1.620 to 1.934, $10^7$–$10^8$ and $10^{14}$ match REVIEW-BLIND and REVIEW-FRACTION, and both are flagged as rough. Good.

**Two halves** (lines 249–253): the numbers 0.066, 0.009, 0.001, 0.074, 0.0067 and 0.0009 match REVIEW-BLIND. REVIEW-BLIND calls them "not certified", and the paper should say so. Proposition 4 is REVIEW-FRACTION's Proposition 1. I checked its proof: for $a$ in the $x$–$z$ plane $J_a$ is real symmetric, Alice's effects are invariant under the partial transpose, and $\operatorname{tr}(XY^\Gamma)=\operatorname{tr}(X^\Gamma Y)$. It is correct. The erfc bound is REVIEW-FRACTION's Proposition 2. It holds for product measurements, planar questions and the limit model only, and the paper says "in the scaling limit (and only there)". I did not re-derive it. It and Proposition 4 have no checker other than their author. Line 317 mentions "the two-halves bound" but not Proposition 4.

**Proposition 5** (lines 257–265) comes from JOINT-NUMBERS §5, which no referee had read. I checked it. Alice's parity is $\pm\sigma_a^{\otimes n}$, and on $|\Phi^+\rangle$ it transfers to Bob's $X^{\otimes n}$, $Z^{\otimes n}$. Bell measurements on the pairs reduce the problem to one Bell pair. Rounding gives a flip variable with mean $\frac4\pi\sum_j\frac{(-1)^j}{2j+1}e^{-(2j+1)^2\pi^2s^2/2}$. Numerically, CHSH is $2.2877$ at $s=0.30$ and the threshold is $s=0.3443$, both matching the paper. The argument about single-qubit blocks is right, by Cauchy–Schwarz. **Correct.**

**Section 6.**

- Theorem 6 is correct. $\mathbb EX_S^2/4s^2=dM/8s^2$, and the light cones of groups separated by strips of $2d$ are disjoint, so $\operatorname{tr}_SE_b$ is a product.
- Theorem 7 matches SHALLOW Theorem B and the ancilla extension. I did not re-derive it.
- The depth list (line 281) and $c_1=3.7\times10^{-4}$, $8\times10^3$ match.
- Entanglement between blocks (line 285): $\mathrm{CHSH}\le8(1+\epsilon)\frac34-4=2+6\epsilon$, and $2.204-0.15=2.054$. Both correct.
- Feedback (line 287): Zi, Yuan, Nie and Zhang, Corollary 4.18 (opened): $O_\varepsilon(1)$ depth in the dynamic 2D model with $O(n^{1+\varepsilon}\operatorname{polylog}n)$ clean ancillas. Correct. Buhrman, Folkertsma, Loff and Neumann §3.3 (opened) puts fan-out, Hamming weight and threshold gates in LAQCC, whose classical controller has log depth. Correct. SHALLOW.md and REVIEW-SHALLOW both say the combined circuit "is described but not written out". The paper drops this and concludes "feedback changes the answer completely".
- Lemma S: I checked the proof. The unsigned group is independent of $b$, $X$ and $Z$ strings are uniform on cosets given $b$, and the signs on $X(S_X)Z(S_Z)$ average to $\operatorname{tr}(X(u)Z(v))/2^n=0$, so $(x,z)$ is uniform. It is correct. **But the paper's statement (line 289) says "for questions $x$ and $z$ Bob applies a Clifford circuit".** The source restricts *Alice's* questions to $x$ and $z$, which is essential (the magic square breaks the general case). Bob's questions are arbitrary.
- Line 293 says "we have not searched for it", and line 314 says "We did not search for Lemma S". SHALLOW.md records a brief search (27 December 2026). It found close relatives: Gatto Lamas and Chitambar, arXiv:2208.04731, Theorem 1; Howard and Vala, arXiv:1112.1516; Tessier et al., quant-ph/0503047. These should be cited, and the sentence corrected.
- Status of Section 6 (lines 269, 317): the paper says one referee found no error and that "three steps (T2 to T4) are written at sketch level". That was the first referee's view. SHALLOW.md then **rewrote T1 to T4, the block count in Theorem B and the small-$\operatorname{tr}E_b$ step for ancillas, and these rewrites have not been refereed again** (SHALLOW.md, Status). The paper must say that instead.
- The abstract (line 50) says "for circuits without feedback the same mechanism gives depth lower bounds". The bounds also need no ancillas, or $o(\sqrt M)$ of them; with unlimited ancillas they are Conjecture 1. The mechanism is also different. SHALLOW.md says results 2 to 5 use only JOINT's Lemmas 3 and 5, not the reversal; the line case (Theorem 6) does use Theorem 1. Line 281 also needs "or ancillas".

**Section 7 numerical claims.** All match their sources except one:

- **Line 300, "In Lemma 2 the observed error was at most 0.39 of the bound".** JOINT.md says 0.39 times $N^{-1}[m_4+\kappa m_2+m_2+\kappa+1]$, while the lemma allows 10 times that. So the observed fraction of the bound is about 0.039. REVIEW-JOINT found at most 0.043.
- "Ten-qubit two-layer circuit, $2^{10}$ outputs" matches REVIEW-SHALLOW's check.
- The sign-flip bounds (2.368 to 2.002), the PPT optima (2.630 to 2.169), the end-to-end test (0.0035 against 0.115), Lemma 4(b) (0.34 to 0.019), Theorem 3 (factors 4 to 3500; 199 and 401 to four decimals) and Proposition 5 all match.

**Introduction.** Line 56 matches Foundations 05: $s\le0.05n^{1/4}$, and the open question in its §"What remains open". The abstract's "above it every Bell signal vanishes" is loose: Foundations 05 proves vanishing only when $s/n^{1/4}\to\infty$. CRITICAL.md now has a two-setting window $0.288\le c_*\le0.55$, which could be cited.

## 3. Prior work (sources opened on 27 December 2026)

- **Miao, arXiv:2611.14295** (PDF text read). Theorem 2 bounds PPT$_{\rm all}$ readouts. The proof text says: "Average H over partial transposes on all subsets of probes to obtain K." The task is guessing whether two distant Ising spins agree. The paper describes this fairly (lines 92, 312).
- **Becker, Datta, Lami and Rouzé, arXiv:1912.06129**, Lemma 16 and (65)–(67) (PDF text read). The Wigner function of $\rho\boxplus\sigma$ at $\lambda=\frac12$ equals $\frac{2^m}{\pi^m}\operatorname{tr}[\rho D(\sqrt2z)J\sigma JD(\sqrt2z)^\dagger]\ge0$, where $J=(-1)^{\sum a^\dagger a}$ is the *unitary* phase-space inversion. The authors add that "the mathematics behind this is known" and cite earlier sources. The paper's line 312 says "The partial-transpose device is known" and calls Lemma 16 "the two-block, position–momentum case of our Step 2". That is an analogy, not their content. They use no partial transpose and no positivity condition beyond product states. JOINT.md says "In our reading", and the paper should too. Line 92's "use it for two blocks" has the same issue. This is a fairness point, not an error in our proofs.
- **Bierhorst, arXiv:2602.15199** (abstract read, PRA 114 L050404). For a general class of device-independent scenarios, entanglement can be shifted from the measurement to the state, so "no black-box measurement scenario requires a specific chosen measurement to be entangled". The paper's description (line 60) is fair. It could add "for a general class of scenarios".
- **Jiang, Zenodo 25137730** (record page read; I could not open the PDF or eq. (3)). The description says the minimum entanglement depth of the effects at the joint-measurement optimum approaches about $1/\sqrt2$ of the batch. "Bounds ... below by a fixed fraction of the batch" (line 312) is fair, but rests on the description only.
- **Turner, Meka and Rigollet, arXiv:1910.13972** (PDF text read). §1 says "Costello [2009] showed that $D_n=\Theta(\sqrt n2^{-n/m})$". The citation in [9] is accurate.
- **Subag, Baruch, Birman and Mann, arXiv:1210.6023** (PDF text read). §§2–3 give both sets of matrix elements, in Pauli's description. Theorem 1 (§4) is the *convergence* of matrix elements under contraction. "Set out side by side" is fair. Lemma 1's exact finite identity follows from §§2–3, not from Theorem 1.
- **Wording.** There is no "first", "new" or "novel". Device independence is denied explicitly on lines 52 and 60. Line 60's "certifies that Bob's measurement coherently joins a macroscopic fraction" is acceptable under the stated trust assumptions. A precise form would be: "is not PPT across any partition into blocks below a fixed fraction".
- **Not cited.** PRIOR.md and FINAL-SEARCH.md list the closest multi-copy Bell works: Liang and Doherty, quant-ph/0604045; Barizien et al., arXiv:2612.24527; Zhang, Wang and Chen, arXiv:2612.26335. The related-work section could mention them in one line, since they ask what joint measurements can do in Bell tests.
- **Search claim** (line 314): FINAL-SEARCH.md supports the claim for the necessity theorem. It does not record a separate search for "the matching sufficiency statement".

## 4. Limitations: what is stated and what is missing

| Limitation | Stated? |
|---|---|
| Trusted source, trusted Gaussian counter, trusted block labels; not device-independent | Yes (lines 52, 60) |
| Losing evidence is not becoming classical | Yes (lines 52, 60) |
| Constants $C,c$ in Theorem 1 not evaluated, so no finite-size prediction | **No.** JOINT.md says so; the paper does not. |
| Ideal Bell pairs | Yes (line 56) |
| Ideal operations by Bob (no gate, readout or ancilla noise); ideal gates in Section 6 | **No** |
| Theorem 2 is total variation only, no rate | Yes (line 205) |
| Theorem 3 is a $\liminf$; no feasible experiment; rough $10^{14}$ | Yes (line 247) |
| Two-halves bound in the limit model only | Yes (line 253) |
| Unrefereed parts | **Partly.** Line 317 names Lemma S and the two-halves bound. It omits Proposition 4 (referee-written, unchecked), Proposition 5 (unrefereed before this report), the TV-to-KL remark in Theorem 2's sketch, and the unrefereed rewrites in SHALLOW.md. It misdescribes the latter as "sketch level". The tagline (line 52) contradicts line 317. |
| Combined constant-depth circuit with feedback not written out | **No** (line 287) |
| Condensation unrefereed | Yes (line 317). This report is now a referee of it. |

## 5. Attempts to break Theorem 1

- **Does any step use more than PPT?** Only Step 2 uses Bob's restriction, and only for the one union $S$ chosen after the look. Every other step uses $\sum_bE_b=I$ and positivity.
- **Partition depending on the question or random.** $T_0$'s law depends on $n$ alone, so this changes nothing.
- **Small noise.** Below $s\approx n^{1/6}$ the bound is vacuous. Proposition 5 shows something of this kind is necessary, so there is no contradiction.
- **Finite-$n$ tension with the numerics.** The PPT optima falling from 2.630 to 2.169 and the decay of the sign-flip bound are consistent with the theorem.

I found no counterexample.

## What remains open

- No one has checked the erfc bound of Proposition 2 in REVIEW-FRACTION, or the rewritten T1 to T4 of SHALLOW.md.
- The shorter proof sketched in REVIEW-JOINT, which avoids Lemmas 1, 2 and 4, is still unchecked. It would make a much more readable main text.
- Theorem 1's constants are not evaluated. Even a crude evaluation would tell us whether the theorem says anything at, say, $n=10^6$.

## Required corrections

1. **Line 52 (tagline) and line 317.** "Each proof was checked by one independent AI referee" is false. Say which results have one referee: Theorems 1 and 2, Theorem 3 (derived by one referee, checked by another), Theorem 6, the entanglement remarks, and Section 6 as first written. Say which have no checker other than their author: Lemma S, Proposition 4, the erfc bound, and the TV-to-relative-entropy remark. Proposition 5 and the condensed text are checked only by this report.
2. **Lines 269 and 317.** Replace "three steps (T2 to T4 of the tube argument) are written at sketch level". Say instead: "after the referee's report, T1 to T4, the block count in Theorem B and the ancilla normalisation step were rewritten; the rewritten passages have not been refereed again."
3. **Line 289.** Lemma S must say that *Alice's* questions are $x$ and $z$ only, and that Bob's questions are arbitrary. The current wording reads as if $x$ and $z$ were Bob's questions.
4. **Lines 293 and 314.** "We have not searched for it" and "We did not search for Lemma S" contradict SHALLOW.md's brief search. State that search, and cite Gatto Lamas and Chitambar (arXiv:2208.04731, Theorem 1) and Howard and Vala (arXiv:1112.1516) as close relatives.
5. **Line 50 (abstract) and line 281.** Depth bounds hold "without feedback and with no, or $o(\sqrt M)$, clean ancillas". Replace "the same mechanism" by "a related mechanism". For $D\ge2$ the bounds use the tube property, not the reversal.
6. **Line 166 (and the step on line 178).** Add to Lemma 4(c): "and $\mathbb E[|V|^{-5/2}\mid\vec\jmath]\le Cn^{-5/4}$". Say on line 178 that Hölder is used with exponents 5 and 5/4.
7. **Line 300.** "At most 0.39 of the bound" should read "at most 0.39 times $N^{-1}[m_4+\kappa m_2+m_2+\kappa+1]$, against the 10 allowed (about 0.04 of the bound)".
8. **Lines 60 or 76–89, and Section 9.** State that the constants $C,c$ of Theorem 1 are not evaluated, so Theorem 1 gives no finite-size prediction. State that all operations, including Bob's gates and readout, are ideal and noiseless.
9. **Line 287.** Add that the combined constant-depth circuit with feedback has not been written out. Also give its costs: a log-depth classical controller reaching the whole device, and $n^{1+\varepsilon}$ ancillas. Soften "changes the answer completely" accordingly.
10. **Lines 92 and 312.** Becker–Datta–Lami–Rouzé Lemma 16 uses a unitary phase-space inversion on product states, and they say the mathematics was already known. Do not call it "the partial-transpose device". Restore "in our reading" for the analogy with Step 2.
11. **Line 203.** Write "$L^1$ distance $\epsilon$" instead of "total variation $\epsilon$", or double the constant. Attribute the remark to the second route's referee and mark it unchecked.

## Optional corrections

1. Line 245: "the gain is $0.0884\,p_m$" should read "above $0.0883\,p_m$".
2. Line 314: drop "nor of the matching sufficiency statement", or run and record a search for it.
3. Notation clashes: $c_0$ is both the noise constant and Lemma 4's threshold (lines 85, 168, 170). $\epsilon$ and $\varepsilon$ (lines 97, 168). $K$ is both the evidence and the Step 1 kernel (line 101). $n$ is both the number of qubits and the vector operator of Lemma 1.
4. Line 253: say the 0.074 lower end is an uncertified limit-model value for one protocol family.
5. Line 219: the value $4.6\cdot10^{-8}$ at $m=4$ was confirmed by only one referee.
6. Line 249: the paragraph headed "Two halves" covers two to four blocks.
7. Line 312: add one line on multi-copy Bell works (Liang–Doherty; Barizien et al.; Zhang–Wang–Chen) as related but asking a different question.
8. Line 121: say Subag et al.'s Theorem 1 is the contraction limit, and that the exact identity follows from their §§2–3 formulas.
9. Line 50: "above it every Bell signal vanishes" should read "when $s/n^{1/4}\to\infty$ every Bell signal vanishes". Consider citing CRITICAL.md's $0.288\le c_*\le0.55$.
10. Line 60: replace "coherently joins a macroscopic fraction" by "is not PPT across any partition into blocks below a fixed fraction".
11. Line 154: $\|f^2\psi\|\le m_4$ holds exactly; the bound as given is harmless but loose.
12. The README of foundations-06 repeats the tagline claim of required correction 1.

## Verdict per result

| Result | Verdict |
|---|---|
| Theorem 1 (JOINT.md proof, with F1 to F8) | **Correct** |
| Theorem 1 as condensed in the paper | **Gap**: Lemma 4(c) missing the $|V|^{-5/2}$ moment (required 6); otherwise follows |
| Consequences 1 to 4, side bound | Correct |
| Lemmas 1, 2, 3, 5 and moments (2) | Correct |
| Lemma 4 | Correct in JOINT.md; gap as condensed |
| Theorem 2 (statement against source) | Correct as a statement; sketch not re-derived here. TV-to-KL remark correct only with $L^1$ wording |
| Theorem 3 and corollary | Correct (constants recomputed) |
| Proposition 4 | Correct |
| Two-halves erfc bound | Not checked here; limit model only; author only |
| Proposition 5 | Correct |
| Theorem 6 | Correct |
| Theorem 7 | Statement matches SHALLOW.md; **gap** in status (rewritten parts unrefereed) |
| Entanglement between blocks (both directions) | Correct |
| Feedback paragraph | Components correct; **gap**: composition not written out |
| Lemma S | Proof correct; **statement wrong as worded** (required 3) |
| Numerical checks (Section 7) | Match sources except line 300 (**wrong** factor of 10) |
| Prior-work descriptions | Fair, except BDLR framing (required 10) |

## Suggested `checks` wording

Theorem 1 worked out again by two independent AI referees (the second also read fixes F1–F8 and the condensed text); its $o(n)$ conclusion found twice for product measurements; Theorem 3 and Propositions 4–5 worked out again by one referee; Lemma S, the two-halves bound and SHALLOW's rewritten steps have no separate check; no specialist review.
