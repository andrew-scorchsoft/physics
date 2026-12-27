# Second referee report on SHALLOW.md: the rewritten passages

27 December 2026. AI-assisted, no specialist review.

## Scope and method

[SHALLOW.md](SHALLOW.md) lists three passages that were rewritten after the first referee and are unchecked:

1. the block count in the proof of Theorem B;
2. steps T1 to T4 of Proposition T;
3. the small-$\operatorname{tr}E_b$ normalisation step in the ancilla extension.

I refereed only these. To judge them I also read the light-cone set-up and Theorem A in section 2, the "Labels kept" paragraph and bound (7) (which T3 and T4 use), Lemma N, and Lemmas 3 and 5 of [JOINT.md](JOINT.md). JOINT has no equation (7); the moment bound (7) is SHALLOW's own, in "Labels kept".

I re-derived each step by hand and tried to break it. Where it helped, I wrote small independent scripts. They are in [shallow-code/review2/](shallow-code/review2/), and each runs in under 15 seconds on one core. I formed my verdict before opening [REVIEW-SHALLOW.md](REVIEW-SHALLOW.md); the comparison is at the end.

Labels: PROVED means every step is correct as written, or needs only a routine sentence. "gap" means a missing argument. FALSE means an error.

## Summary

| Passage | Verdict | Weakest point |
|---|---|---|
| 1. Block count in Theorem B | PROVED | Unstated trivia: incomplete boundary cubes must be dropped |
| 2. T1 to T4, with "Labels kept" and (7) | PROVED (no error found) | T3: the comparison through Lemma 3 chains (7), (8), the kick bound and Cauchy–Schwarz in one sentence. Every link holds |
| 3. Small-$\operatorname{tr}E_b$ normalisation | PROVED, with two missing sentences | The order of "move to the grid" and "split over $z$" is not stated. In one order the mesh $n^{-20}$ is too coarse. Either order works once said |

I found no FALSE step and no gap that needs a new idea.

## 1. The block count in Theorem B

**Claim.** In the proof of B from T and A, the lattice case uses cubes of $\max\big((20Dd)^D,C(R_0^2/\rho)^2\big)$ qubits, so $M\asymp n/\max(d^D,C(R_0^2/\rho)^2)$. Then $t_i\ge c\rho/\sqrt M$, $\sum_it_i\gg\ln n$, $t_i\le1$, and $|\xi|^2\le0.01t_i$. The arbitrary-layout case uses clusters of fixed size $k\ge C(R_0^2/\rho)^2$ and $M\ge n/(k\ell^{10})-1$.

**Checks.**

- *Grid and union bound.* $\|\partial_vA_\xi\|\le\|v\cdot J\|=n/2$ for a unit vector $v$, so $\chi_b$ is $n$-Lipschitz. A true pair with $|\chi_b|\ge n^{-10}$ gives a grid pair, at mesh $n^{-20}$, with $|\chi_b|\ge n^{-10}/2$ and $|\xi\times\xi'|\ge\rho/(2\sqrt n)$. There are about $R_0^6n^{119}$ grid pairs. Markov at level $n^{-40}/16$ then needs $c_1\sum_it_i\ge C\ln n$ with $C\approx170$. This is correct.
- *Lattice, lower bound on $t_i$.* $\gamma\ge0.9|\xi\times\xi'|\ge0.45\rho/\sqrt n$. With cube side $\ell_0\ge20Dd$ and margin $5d$, $|I'_i|\ge(1-\frac1{2D})^D\ell_0^D\ge\frac12\ell_0^D\asymp n/M$. So $t_i=\gamma\sqrt{|I_i'|}\ge c\rho/\sqrt M$, and $\sum_it_i\ge c\rho\sqrt M$. Since $d^D\ln^2n/n\to0$ and $R_0,\rho$ are fixed, $M/\ln^2n\to\infty$, so $\sqrt M\gg\ln n$. Correct.
- *Upper bound $t_i\le1$.* $\gamma\le1.1R_0^2/\sqrt n$ and $|I_i'|\le\ell_0^D\asymp n/M$, so $t_i\le CR_0^2/\sqrt M\to0$. Correct.
- *Hypothesis $|\xi|^2\le0.01t_i$.* It needs $R_0^2/\sqrt n\le0.0045\,\rho\sqrt{|I'_i|}/\sqrt n$, that is $|I'_i|\ge(222R_0^2/\rho)^2$. The cube has at least $C(R_0^2/\rho)^2$ qubits, and $|I'_i|$ is at least half of it, because whichever term attains the maximum, $\ell_0\ge20Dd$. Correct, with $C\approx10^5$. This also covers the size floor of about $8.3\times10^3$ noted after Theorem A, since the hypotheses force $\rho\le R_0^2$.
- *Containment.* $I_i=N_bN_fN_bN_f(I_i')$ grows $I'_i$ by $4d$ and $N_f(I_i)$ by $5d$. Nearest-neighbour cones lie in the $\ell^1$ ball of radius $d$, which lies in the $\ell^\infty$ ball. So $N_f(I_i)$ stays in its cube, and the sets are disjoint. Correct.
- *Arbitrary layout.* The five-step relation $F=N_fN_bN_fN_bN_f$ has $|F(x)|\le\ell^5$. Its inverse has the same form with $f$ and $b$ swapped. So the inputs conflicting with $x$, $F^{-1}(F(x))$, number at most $\ell^{10}$. Greedy selection removes at most $k\ell^{10}$ inputs per cluster, so $M\ge\lfloor n/(k\ell^{10})\rfloor$. Then $t_i\ge0.45\rho\sqrt{k/n}\ge100R_0^2/\sqrt n$ once $\sqrt k\ge222R_0^2/\rho$. Also $t_i\le1.1R_0^2\sqrt{k/n}\le1$, and $\sum_it_i\ge c\rho\sqrt n/(\sqrt k\,2^{10d})-O(n^{-1/2})\gg\ln n$. Correct.
- *Depth bound.* $2^{10d}\ge c\sqrt n/\ln n$ gives $d\ge\frac1{20}\log_2n-\frac1{10}\log_2\ln n-C$. Correct. "By uniformity" is fair. Proposition T uses the tube property only at $R_0=2A/c_0$ and $\rho=2\lambda/A$. With $d^D=\varepsilon n/\ln^2n$ we get $\sum_it_i\ge c\rho\ln n/\sqrt\varepsilon$, so a small enough $\varepsilon(\delta,c_0)$ works.

**Minor points (no effect on the result).**

- Cubes cut by the boundary of the lattice, or a side length that is not an integer, should simply be dropped. This changes $M$ by a constant factor.
- Bob's classical post-processing and random choice of circuit are not discussed here. The tube property is checked for the full output string, with the circuit label as part of $b$. Coarse-graining by Bob can only lower $K$, since a local model for the fine outcomes, coarse-grained, is local, and relative entropy does not increase under processing. One sentence would settle it.

**Numerics** ([check_blocks.py](shallow-code/review2/check_blocks.py)). Random two-qubit layouts ($n=3000$, $d=1,2$): greedy clusters gave pairwise disjoint $N_f(I_i)$, $\max|F(x)|\le\ell^5$ and at most $\ell^{10}$ conflicts. The real values were far below these bounds (12 and 22 at $d=2$). A $2$D brickwork lattice at $d=1,2,3$ with $\ell_0=40d$: $|I'|/\ell_0^2=0.56\ge\frac12$, and $N_f(I)$ stayed inside the cube.

**Verdict: PROVED.**

## 2. Proposition T, steps T1 to T4

### T1 (the gentle look)

- $N_c$ is self-adjoint because $G$ is real and radial, so $\hat g$ is even. Plancherel in $c$ gives $\int N_cXN_cdc=(2\pi)^3\int\hat g(\eta)^2A_\eta XA_\eta^\dagger d\eta$, and $\int w=1$ from $\int G^2=(2\pi)^{-3}$. Correct.
- The twirl of $\Pi^a_m$ commutes with $J_a$. Conjugation by $e^{i\theta J_a}$ maps $A_\eta$ to $A_{R\eta}$, and $w$ is radial. The twirl also commutes with $\hat\jmath$ and acts as $X_j\otimes I_{\rm mult}$. So it is diagonal in $m$ within each sector, with entries $K_j(m'|m)\ge0$ summing to one over $m'$. The coupling $(j,m,b)\to m'$ with the same $b$ is legitimate. Correct.
- The mean square shift is computed in the maximally mixed state. $\sum_{m,m'}(m-m')^2\operatorname{tr}(\Pi_mA_\eta\Pi_{m'}A_\eta^\dagger)=\|[J_a,A_\eta]\|_2^2=\operatorname{tr}\big((J_a-A_\eta J_aA_\eta^\dagger)^2\big)$. Here $|(1-\mathcal R_\eta)a|\le|\eta|\le\tau_0$ and $\tau((v\cdot J)^2)=|v|^2n/4$. So the shift is at most $\tau_0^2n/4$, and $H^2\le\tau_0^2n/(16s^2)=\lambda^2/(16c_0^2)$. Correct, constant included.
- The label density $\tau(N_c^2)$ is free of both questions, because $\sum_bE_b=I$. Correct.

### T2 (moments, the induction)

- *Integration by parts.* $c_aN_c=-i\int e^{-i\eta\cdot c}\partial_aF\,d\eta$, with no boundary terms because $\hat g$ has compact support. So $D_aN_c\leftrightarrow J_aF+i\partial_aF$. By Duhamel, $\partial_aA_\eta=i(\mathcal JJ)_aA_\eta$ with $\mathcal J=\int_0^1\mathcal R(u)du$. Hence $\Phi\mapsto[J_a,\Phi]+\Phi((1-\mathcal J)J)_a+i\partial_a\Phi$. I re-derived this, including the order of the factors. Correct.
- *Weights.* $\int d\eta\,\tau(|\Phi A_\eta|^2)\le C\tau_0^{2(r-l)}n^k=C\lambda^{2(r-l)}n^{(l-r)/2+k}=C(\lambda)n^{2w}$. Correct. The bound $\tau(|m(J)|^2)\le C_kn^k$ holds because a nonzero normalised trace of a product of $2k$ single-spin Paulis needs every site at least twice.
- *Induction.* Writing $1-\mathcal J=\sum_c\eta_c\alpha_c$ uses Hadamard's lemma, and $\mathcal J$ is entire in $\eta$. Each piece of the map changes the weight by $0$, $+\frac14$ or $+\frac14$, as stated. $\partial_a$ on $\alpha$ changes nothing. The class is closed under the map. Correct.
- *$p=1$.* The two terms have norms squared $C\tau_0^2n=C\lambda^2\sqrt n$ and $C\tau_0^{-2}=C\lambda^{-2}\sqrt n$. The cross term vanishes because $\tau(J_b)=0$. Correct.
- *With a small rotation.* $D_aA_\xi=A_\xi(D_a+((\mathcal R-1)J)_a)$. Each extra factor has a coefficient $O(R)=O(A/(c_0n^{1/4}))$ and one more $J$, so it costs $R^2n=A^2\sqrt n/c_0^2$, an effective weight of $+\frac14$. Later $D$'s act on $J_b\Phi$, which is still in the class. Correct.

**Numerics** ([check_T2b.py](shallow-code/review2/check_T2b.py)). For one spin $j=\frac32$, I computed $\int dc\,\tau(|D_{a_1}\cdots D_{a_p}N_c|^2)$ directly on a $c$-grid by FFT. I compared it with $(2\pi)^3\int\tau(|\Phi_p|^2)$ from the map, for words of length 0 to 3. $\mathcal J$ came from its trace definition, and its closed form matched to $2\times10^{-16}$. The two sides agreed to six or more significant figures; for example, $530.937803$ against $530.937803$ for the word $(0,1,2)$. For accuracy on a grid I used a Gaussian $\hat g$, since integration by parts needs only rapid decay. (A first attempt with the compact bump at a coarse mesh disagreed, by up to a factor of 2 at $p=2$. That was discretisation of the bump's steep edge, and it went away with the Gaussian and a spectral derivative.) This tests the map and its sign conventions. It does not test the scaling in $n$, which rests on the weight count above.

### "Labels kept" and bound (7)

These are not on the list of rewritten passages, but T3 and T4 rest on them, so I checked them.

- $\sum_aD_a^2=\hat\jmath(\hat\jmath+1)+|c|^2-2c\cdot J\ge(|c|-\sqrt{j(j+1)})^2$, because $c\cdot J\le|c|j\le|c|\sqrt{j(j+1)}$. Correct.
- The window $\sqrt n/A\le|c|\le A\sqrt n$. Outside it, either $(|c|-\sqrt{j(j+1)})^2\gtrsim n/A^2$, with weight at most $CA^2\lambda^{-2}/\sqrt n$ by (6) at $p=1$, or $j$ lies in a set of weight $O(A^{-3})+O(e^{-cA^2})$. Small in the double limit. Correct.
- Markov for "weight $O(n^{-p/2})$". Use $(\sum D^2)^{2q}=|(\sum D^2)^q|^2$ and (6) at order $2q$. The directions $e_{1,2}(c)$ depend on $c$, but the coefficients are bounded, and $D_1^2+D_2^2$ commutes with $D_3^2$, so $(D_1^2+D_2^2+1)^p\le(\sum D^2+1)^p$. Correct.
- The identity $(\hat\jmath+\frac12-u\cdot J)(\hat\jmath+\frac12+u\cdot J)=J_1^2+J_2^2+\frac14$. I checked it symbolically and on matrices. On $u\cdot J\ge\sqrt n/(2A)$ the second factor is at least $\sqrt n/A$, giving $\hat\nu+\frac12\le A(D_1^2+D_2^2+\frac14)/\sqrt n$. All factors commute. Correct. So (7) holds on the kept labels.

### T3 (one oscillator, inequality (8) on all of Fock space)

- *Holstein–Primakoff.* $J_+|j,m\rangle=\sqrt{(j-m)(j+m+1)}|j,m+1\rangle$ becomes $\sqrt{2j-\hat\nu}\,a$, and $q_+=\sqrt{2j}\,a$. I re-derived both, including the shift in the argument of the root.
- *(8) on levels $\nu\le2j$.* $|\sqrt{2j-\nu}-\sqrt{2j}|\le\nu/\sqrt{2j}$ gives $C\|\hat\jmath^{-1/2}(\hat\nu+1)^{3/2}\varphi\|$, and $\xi_u\hat\nu$ gives $\|(\hat\nu+1)\varphi\|$. At $\nu=2j$, $q_-$ leaks to level $2j+1$ with norm about $2j$. The right side is also of order $j$. Correct.
- *(8) on levels $\nu>2j$.* $\bar J_\xi=SJ_\xi S^\dagger$ is zero there, and $\|X_\xi\varphi\|\le j\|\varphi\|+C\sqrt j\|(\hat\nu+1)^{1/2}\varphi\|\le C\|(\hat\nu+1)\varphi\|$ since $j<\nu/2$. Splitting $\varphi$ by level is legitimate because $\hat\nu$ is diagonal. Correct.
- *Kicks.* $e^{i\theta X_a}$ is a phase times a displacement by $O(|\theta|\sqrt{\hat\jmath})$. Normal-ordering $D^\dagger(\hat\nu+1)^mD$ gives the stated bound for integer $m$. For $m=\frac32$, use $\|(\hat\nu+1)^{3/2}\varphi\|^2\le\|(\hat\nu+1)\varphi\|\,\|(\hat\nu+1)^2\varphi\|$. The paper does not say this. It is routine.
- *Comparison through JOINT's Lemma 3.* $\bar J_a$ is bounded (by $n/2$), and every vector in the range of $S$ has $\nu\le2j\le n$, so it lies in the domain of $X_a$, which the unitary group preserves. So the Duhamel step, with the supremum outside the sum over $b$, holds as in JOINT. The cost is
$$\mathbb E\,\theta^2\Big[C(1+|\theta|\sqrt{\hat\jmath})^4(\hat\nu+1)^2+C\hat\jmath^{-1}(1+|\theta|\sqrt{\hat\jmath})^6(\hat\nu+1)^3\Big].$$
$\hat\jmath$ commutes with $N_c$, so its moments are those of the maximally mixed state, with $\hat\jmath/s^2=O(1)$. Using Cauchy–Schwarz, (7) and $\hat\jmath\ge\sqrt n/(2A)$, this is $C(\lambda,A,c_0)/s^2\to0$. Leakage beyond $\nu=2j$ is bounded crudely by $C\|(\hat\nu+1)\varphi\|$ and paid for by the factor $\mathbb E\theta^2\sim s^{-2}$. No separate leakage estimate is needed, as the text says. Correct. Ignored labels cost at most twice their weight.

**Numerics** ([check_ineq8.py](shallow-code/review2/check_ineq8.py), [check_ineq8_norm.py](shallow-code/review2/check_ineq8_norm.py), [check_ineq8_sparse.py](shallow-code/review2/check_ineq8_sparse.py)). I built $\bar J_\xi$ and $X_\xi$ on a truncated Fock space, with vectors kept below the cut-off so that $q_{1,2}$ act exactly. Then I computed $n_8=\max_\xi\|(\bar J_\xi-X_\xi)(A+B)^{-1}\|$ with $A=\hat\nu+1$ and $B=j^{-1/2}(\hat\nu+1)^{3/2}$. The best constant in (8) lies between $n_8/\sqrt2$ and $n_8$. Results: $n_8=0.43,\,0.55,\,0.63,\,0.68,\,0.74,\,0.78,\,0.85,\,0.90,\,0.94$ at $j=5,20,50,100,200,400,1600,6400,25600$. The slow rise is the diagonal term $\nu/\big((\nu+1)+(\nu+1)^{3/2}/\sqrt j\big)$, which tends to $1$ for $1\ll\nu\ll j$. Term by term the constant is at most about $2$ for every $j$. So (8) holds with an absolute $C$, which the numbers support.

### T4 (phase-space functions, Lemma N, tails)

- *The two exact facts.* The planes $ju+q$ are parallel for fixed $c$. Pushing forward under $T\mapsto a\cdot T$ gives $j(a\cdot u)+a_\perp\cdot q$ plus $sZ$, which is $X_a+sZ$ by the marginal property of the Wigner function. When $a_\perp=0$ the pushforward is a point mass of weight $\operatorname{tr}\omega$. $\sum_bV_{b,c}$ uses $\omega_c=2^{-n}SN_c^2S^\dagger$. Correct.
- *Lemma N.* The kernel is $\propto r^{\hat\nu}$ with Wigner variance $\frac j2\frac{1+r}{1-r}=v$, which gives $r=(v'-\frac12)/(v'+\frac12)$. Displacements average $|\mathcal K_0|$ to a multiple of $I$, and $\|\mathcal K_0\|_1/\operatorname{tr}\mathcal K_0=(1-r)/(1-|r|)=\max(1,1/(2v'))$. Correct (wording: "effect" should read "positive operator").
- *Tails.* $|\mathcal K_0|\propto|r|^{\hat\nu}$ is a thermal state, so $|V_{b,c}|\le\max(1,\hat\jmath/2s^2)$ times the density of an honest heterodyne-type reading $T^+$. Its in-plane noise variance $\frac j2\frac{1+|r|}{1-|r|}$ equals $j^2/(4s^2)$ if $s^2<j/2$ and $s^2$ otherwise (checked symbolically). The second moments of the Wigner function are $\operatorname{tr}\omega q_i^2$, since the Weyl symbol of $q_i^2$ is $q_i^2$. With $j-|c|=\hat\nu+D_u$ and $\|q_i\varphi\|\le\|D_i\psi\|+\|(\bar J_i-q_i)\varphi\|$, (6) at $p=1$, (7) and (8) give
$$\mathbb E|T^+-c|^2\le C\sqrt n\big(\lambda^{-2}+A^2/c_0^2+c_0^2\big)+C(\lambda,A,c_0)\quad(j\le A\sqrt n).$$
Chebyshev with $\Lambda^2=\lambda^{-2.1}\sqrt n$ and the factor $\max(1,A/2c_0^2)$ gives $C(A/c_0^2+1)\big(\lambda^{0.1}+\lambda^{2.1}(A^2/c_0^2+c_0^2)\big)+o(1)$. The coefficient is cubic in $A$ and does not involve $C_*$. Correct.

**Numerics** ([check_lemmaN.py](shallow-code/review2/check_lemmaN.py), [check_T4algebra.py](shallow-code/review2/check_T4algebra.py)). I computed Wigner functions of Fock states and random states from wave functions, smoothed them by FFT and integrated $|W*N(0,v'I)|$. Every value lay below $\max(1,1/(2v'))$, and equalled $1$ for $v'\ge\frac12$. At $v'=0.05$ it was $1.34$ to $1.65$ against a bound of $10$. The bound is loose for low states, which does no harm.

**Verdict on T1 to T4: PROVED, as a written argument. I found no error in the rewritten steps, and the constants are consistent.** The weakest point is the one-sentence comparison in T3. It is correct, but a reader must reconstruct the cost expression above for themselves.

## 3. The small-$\operatorname{tr}E_b$ normalisation step

- $\operatorname{tr}(E_bA_\xi)=\langle b|U(A_\xi\otimes|0\rangle\langle0|)U^\dagger|b\rangle=2^{-a_0}\sum_z\langle b|U(A_\xi\otimes Z^z)U^\dagger|b\rangle$. $\operatorname{tr}E_b\le1$ and $\sum_b\operatorname{tr}E_b=2^n$, so $p_b\le2^{a_0}\cdot2^{-(n+a_0)}$. Correct (checked numerically, [check_ancilla.py](shallow-code/review2/check_ancilla.py)).
- The discarded set $\{\operatorname{tr}E_b\le n^{-20}2^{-a_0}\}$ has true weight at most $n^{-20}$. Correct.
- On the rest, $|\chi_b(\xi)|\ge n^{-10}$ implies $|\operatorname{tr}(E_bA_\xi)|\ge n^{-30}2^{-a_0}$, and an average that large has some term $|f_z(\xi)|\ge n^{-30}2^{-a_0}$. Correct.
- Theorem A per $(z,z')$, then Markov under uniform $b$ at level about $n^{-120}2^{-4a_0}$, then the factor $2^{a_0}$ to pass to true weight, and the union over $4^{a_0}$ pairs. This gives $2^{7a_0}n^{O(1)}e^{-c_1\sum t_i}$ per grid pair. Correct, and of the stated form $2^{Ca_0}n^Ce^{-c_1\sum t_i}$.
- The conclusion "below $n^{-10}$ when $a_0+\ln n\ll\sum t_i$", with $\sum t_i\ge c\rho\sqrt M$ on a lattice and $\ge c'\sqrt n/2^{10d}$ in general, gives the two stated conditions. Correct.

**Two missing sentences (gap, routine).**

1. *Order of the grid step.* The proof of B uses mesh $n^{-20}$ against the threshold $n^{-10}$. If one first splits into $z$ and then discretises $f_z$, the Lipschitz error $\sim n^{-19}$ swamps the threshold $n^{-30}2^{-a_0}$. The mesh would then have to be about $n^{-31}2^{-a_0}$, giving $2^{6a_0}n^{O(1)}$ grid pairs. That is still absorbed by $2^{Ca_0}n^C$. Alternatively, move to the grid first using the *normalised* $\chi_b$. It is $n$-Lipschitz too, because $|\operatorname{tr}(E_b(v\cdot J)A)|\le\frac n2\operatorname{tr}E_b$. Then split at the grid point with threshold $\frac12n^{-30}2^{-a_0}$. Either way the result stands, but the text should say which.
2. *Clusters are Alice's wires.* In Theorem A with ancillas, $h(J)$, $\tau(e^{i\gamma J})$, $k=|I'|$ and $t_i$ must refer to the wires that carry $A_\xi$. So the clusters $I'_i$ should be taken among Alice's input wires. The ancilla wires may lie in $I_i\setminus I_i'$, where $g_\omega=1$ on them. On a lattice of $n+a_0$ sites, at most $a_0=o(\sqrt M)$ cubes contain an ancilla. Dropping them keeps $M$ of the same order. Not stated, but harmless.

**Verdict: PROVED, once these two sentences are added.**

## Attempts to break the passages

- *Block count.* I looked for a regime where $t_i\le1$ and $|\xi|^2\le0.01t_i$ cannot hold together. They need $\sqrt{|I'|}\in[222R_0^2/\rho,\,\sqrt n/(1.1R_0^2)]$, which is non-empty for large $n$. Small $d$ with huge $R_0^2/\rho$ is covered by the second term of the maximum. I found no failure.
- *T2.* I looked for a term of weight above $p/4$, for example a bare $J^2$ with no factor of $\eta$. None can arise. In $D_a$ the $J_a$ cancels against the leading part of $\partial_aA_\eta$, leaving $(1-\mathcal J)J=O(\eta)J$. The numerical map test confirms the cancellation.
- *(8).* I tried edge states $\nu=2j,2j\pm1$, high levels $\nu\gg j$ and random vectors. The best constant stays below $1$ up to $j=25600$.
- *Normalisation.* Could $b$ with tiny $\operatorname{tr}E_b$ carry real weight? No: their total is at most $n^{-20}$, whatever the circuit.

## Comparison with the first referee (read after my verdict)

[REVIEW-SHALLOW.md](REVIEW-SHALLOW.md) asked for the block count without the cap $M\le\ln^3n$, an expanded T2 induction, the T3 leakage and lower bound on $j$, a written T4 tail estimate, and one more sentence on the $\operatorname{tr}E_b$ normalisation. The rewrite does all five. Where that referee called leakage "tiny by (7)", the rewrite instead bounds it crudely and pays with $\mathbb E\theta^2$. I checked that this works. My two new points, the grid order and the Alice-wire clusters, are both in the ancilla passage. Neither threatens the result.

## Verdicts

| Passage | Verdict |
|---|---|
| 1. Block count in Theorem B | **PROVED.** Every constant checks. Drop incomplete boundary cubes, and say that Bob's coarse-graining can only lower $K$ |
| 2. T1 to T4 (with "Labels kept" and (7)) | **PROVED** as a written argument, no error found. Weakest point: the compressed cost estimate in T3 |
| 3. Small-$\operatorname{tr}E_b$ normalisation | **PROVED** once two routine sentences are added: the order of the grid and $z$ steps, and clusters taken among Alice's wires |

**Suggested `checked` wording for the Status section of SHALLOW.md:**

> The rewritten passages (the block count in Theorem B, T1 to T4 with "Labels kept" and (7), and the small-$\operatorname{tr}E_b$ step) were re-read line by line by a second independent AI referee, who found no error ([REVIEW-SHALLOW-2.md](REVIEW-SHALLOW-2.md)). That referee recomputed (8), Lemma N, the T2 map and the block construction with their own code. How checked: 👀 Read only, with ✍️ worked-out-again numerical checks of those four ingredients. Two routine sentences are still to add to the ancilla step. T5 to T7 were not re-read in this round. Not checked by a specialist.

## What remains open

- T5 to T7, especially the $\lambda^{0.175}$ margin in T6 item 2, were outside this review. Nobody has re-read them since the first referee.
- No computation tests Proposition T as a whole. The scaling of (6) in $n$ rests on the weight count alone. A sector-by-sector numerical check of (6) at $p=2$ for $n$ up to a few hundred is feasible, and would be the next test.
- An explicit $C_*$ and an explicit absolute constant in (8), here at most about $2$, would turn the asymptotic statements into checkable inequalities.
