# Referee report on JOINT.md

D120 · 27 December 2026. AI-assisted, no specialist review. The referee did not take part in the proof and did not open JOINT-BLIND.md or JOINT-NUMBERS.md. Every displayed inequality was re-derived by hand. The key identities were also tested with separate code.

## Overall verdict

**The theorem is correct as stated, and the proof is complete.** I found no error that changes a constant's role, an exponent or a logarithm. The fixes below are to wording and to the order in which constants are chosen. No counterexample was found.

A much shorter proof of the headline ($k=o(n)$, $s\ge c_0n^{1/4}$ gives $K\to0$) looks available. It drops the rotor (Lemmas 1 and 2), the kicks, the length estimate and all of Lemma 4. It is a sketch below, and nobody has checked it.

## Verdict per step

| Step | Verdict |
|---|---|
| Reductions, monotonicity in $s$ | Correct |
| 0. Merging, sectors, (J1), (J2) | Correct |
| 1. Gentle look | Correct after a wording fix (F1) |
| 2. Reversal, moments (1) | Correct |
| 3. Lemmas 1, 2, 3, kicks (2), inequality (3) | Correct, with two conventions to state (F2, F3) |
| 4. Length, one shared law | Correct. One sentence should be sharper (F4) |
| 5. Lemma 4, assembling | Correct after stating which constants may depend on $A$ (F5) |
| 6. Lemma 5, reference model, (5) | Correct |
| 7. Two cases, final form | Correct, with a small remark (F6) |
| Consequences 1 to 4, side bound | Correct. Consequence 2 needs one word (F7) |

## Details on the targets

**PPT under step 0.** The total-spin projector of a group is real in the computational basis. So $(P E P)^{T_S}=P\,E^{T_S}P\ge0$ for a product $P$. Partial trace over the multiplicity spaces commutes with partial transposition. Unions of merged groups are unions of blocks. Positivity of a partial transpose does not depend on the local basis, so transposing in a basis of $V_j$ is allowed. Adding the remainder gives sizes at most $(2h-1)+(h-1)<3h$. Correct.

**Step 1, fixed axis.** The cost bound does hold for each fixed $a$. The kernel involves $\int du$ over the whole sphere at fixed $a$, and $\int\|[a\cdot J,M_u]\|_2^2du$ depends only on the relative direction. So averaging over $a$ at fixed $u$ gives the same number. No average over questions is used. I also checked that $K$ is symmetric, that it factorises over groups with $b$ kept, and the truncated geometric estimate. Numerically, with one random fixed $a$ and quadrature in $u$, the averaged effect was diagonal to $10^{-15}$. The cost was 0.29 to 0.76 of $\lambda j/6$ in four cases.

**Signs chosen after $u$.** For fixed labels the effect $E_b$ is a fixed operator, and $S$ is one of the unions covered by PPT. The rule uses only $\vec\jmath$ and inner products of the $u_i$. It does not use $b$ or $a$. Correct.

**$\Theta_S$ on products.** $\Theta_S(AXA)=\Theta_S(A)\Theta_S(X)\Theta_S(A)$ holds for product $A$ and *any* $X$, by linearity in $X=\sum X_S\otimes X_{S^c}$. This is what is needed, since $E_b$ and the spectral projections of $\sum_i a\cdot J^i$ are not products.

**Marginals of $(N,q)$.** $(J^\pm)^2$ is fixed by $\Theta_S$, because distinct spins commute and signs cancel in pairs. So the two pictures give the same law, even jointly with $b$. Checked to $10^{-15}$.

**Moments (1).** Re-derived. The three pairings are each bounded using $\|C\|_2\le\operatorname{tr}C$ for the positive matrix $C_{dc}=\mathbb EX_dX_c$. The double commutator gives $+2\mu^2$. $27+32=59$. $\mathbb E\nu^2\le2/\lambda^2$ is right for $\lambda\le1$.

**Lemma 1.** The recursion was solved by hand, including $l=0$, $l=|q|$ and half-integers. An independent test built $\Upsilon$ explicitly from Clebsch–Gordan coefficients and monopole harmonics, with $n$ computed by quadrature. $\Upsilon D_c=A_c\Upsilon$ held to $2\times10^{-14}$ for $(\frac32,1),(2,2),(\frac12,3),(\frac52,\frac32),(0,\frac32),(\frac72,\frac12)$, with the levels $l=N$ and $l=N+1$ included. With the standard phase convention and the order $(j_+,j_-)$ all phases are $+1$, so no phase needs to be absorbed.

**Lemma 2 and vectors outside the range of $\Upsilon$.** This is legitimate. $A_a$ is *defined* on all of $\mathcal K_q$ by its formula. It is bounded there. Lemma 2 is proved for every vector in the domain, and case $t>N$ covers $l\ge N$. Lemma 3 is applied to $X=A_a$ on $\mathcal K_q$ with $\Upsilon\omega_b\Upsilon^\dagger$. It gives the right law because the range is invariant under $A_a$. $J$ is unbounded, but multiplication by $e^{i\tau t\cdot n}$ is smooth and preserves the domain of $J^2$. The relation $e^{-i\tau t\cdot n}Je^{i\tau t\cdot n}=J-\tau t\times n$ is exact, and (2) follows with the stated constants. Test: 60 nearly reversed pairs, kicks $\tau\in\{0,0.05,0.15,0.3\}$, up to 13% of the weight outside the range. The ratio of $\|R_a\varphi\|$ to the bound was at most $0.043$. The ratios in (2) were at most $0.94$ and $0.88$. The length estimate in step 4 reached $0.07$ of its bound.

**Lemma 3 and (3).** Correct. In (3) the powers of $N$ and $\theta$ are assigned correctly, and only good sectors are used in the terms with $1/|V|^2$.

**Step 4, gluing.** Correct, and this is the neatest point of the proof. What is needed is (i) $\hat T$ is uniform and independent of $\varrho$ after averaging the labels, (ii) $\varrho$ is a function of (labels, $N,q$), whose law is common to both pictures, and (iii) $L$ is drawn given $\varrho$ only. Then $(\varrho,L)$ has exactly its old-picture law, so its cost can be computed there with labels restored. $\hat T$ is independent of $(\varrho,L)$. $L$ has the law of the total spin of $n$ maximally mixed qubits, because the averaged old state is $I/2^n$ and $L$ does not involve $S$. So $T_0$ has a law depending on $n$ alone. It does not depend on $a$, $y$ or the partition. It is legitimate that $L$ is not a joint reading with $T$. Only the marginal cost is used.

**Lemma 4.** The order $c_0$, then $C_0$ (hence $\epsilon$, $\theta_0$), then $M_0$, then $A$, then $n_0$ works. The low part is a legitimate lower bound because all cosines are nonnegative there. The high part uses only independence of the $u_i$ given $\vec\jmath$. The greedy vector $w$ enters through $|\cos(\xi\cdot w)|\le1$. The net argument, the choice of $R$, and (c) are right. Probabilities are conditional on $\vec\jmath\in\mathcal L$ throughout, as required for the later Hölder step with $W$ held fixed.

**Assembling.** All nine terms were re-derived. They come from (3) with $\mathbb E|V|^{-2}\le C/n$ and Hölder with exponents 5 and 5/4. The checks against $z\varepsilon_M$ are right.

**Lemma 5, (5), step 7.** Correct. The Gaussian integral equals $\frac{S}{s\sqrt{2S-s^2}}\exp\frac{(m-m')^2}{2S-s^2}$ with $S=s_j^2$. The stated bound is then loose by a factor two in the exponent.

**$K$ non-increasing in $s$.** Correct. Adding noise to Alice's answer maps a local model at $s$ to one at $s'>s$ and cannot raise relative entropy.

**Infinite settings and continuous outcomes.** The estimates are uniform in $a$, $y$ and the partition, and use one shared law. So the result extends to infinite question sets, given measurability. For a continuous outcome take the operator density of the measurement. It exists in finite dimension and is PPT almost everywhere. Sums over $b$ become integrals. The note claims only finite $b$, which is safe.

## Fixes requested (all minor)

- **F1.** Step 1: replace "Averaging over $a$" by "By rotation invariance the integral over $u$ at fixed $a$ may be replaced by an average over $a$ at fixed $u$". As written a reader may think only an average over questions is bounded.
- **F2.** State that $\hat\kappa$ is arbitrary when $\kappa=0$ (then $c(\kappa)=0$), that $j_-=0$ when $S$ is empty, and that the lexicographic rule always acts, since $\eta$ and $-\eta$ tie.
- **F3.** In Lemma 3 say that Cauchy–Schwarz in $\tau$ is applied *before* the sum over $b$, so that the supremum sits outside the sum.
- **F4.** Step 4: "independently of everything else" should be "conditionally independent of everything else given $\varrho$".
- **F5.** Say that $c_0,C_0,\theta_0,c_1,c_2,c_6,M_0$ do not depend on $A$. Then $A$ is fixed by $Ac_6/4>1/6$, then $n_0$ and the outer constants $C$ may depend on $A$.
- **F6.** $\varepsilon$ can exceed $e$ at moderate $n$ (near $n=e^6$), which makes $\ln(e/\varepsilon)$ negative. This is covered by "$n$ and $n/k$ large", but step 7 should say it.
- **F7.** Consequence 2: "large $n$" depends on $\delta$ and $c_0$.
- **F8.** Step 4: the factor $2/(\sqrt3N)$ may be $1/(\sqrt3N)$. Harmless.

The status line should say that a referee has read this version, and that later changes are unchecked.

## Attempts to break the statement

- **Entangled target with product Bob.** Bob would need each block to correlate with both $e^{i\theta J^i_x}$ and $e^{i\theta J^i_z}$. A product strategy loses a constant factor per block, which fits $e^{-cn/k}$ and gives no counterexample.
- **Adaptivity.** Adaptive protocols have separable effects, so they are inside the class. Question-dependent and random partitions cannot help, since $T_0$ has one law for all of them.
- **Unequal blocks.** One block of size $n-o(n)$ has $k\sim n$ and the theorem claims nothing there. Many small blocks merge into groups. A mixture of sizes is controlled by the largest.
- **Small noise.** For $k$ just under $n/\ln n$ and $s\ll n^{1/6}$ the bound exceeds the side bound, so there is no claim to break. At $s=0$ blocks do violate (below).
- **Lemma 4 with extreme spins.** Groups with atypical spins sit in $\mathcal L^c$ and cost at most $e^{-cM}$.

**PPT optimum at small size.** NUMERICAL. For Alice's rule of SPIN.md I computed the best CHSH value over all PPT binary measurements by operator splitting. Each entry is bracketed by a feasible measurement and a dual bound, from 0.0001 to 0.01 apart. The value shown is the upper bound at the best $t$ tried. Spins are fixed per group and $n$ is matched through $\sum j(j+1)=3n/4$.

| groups | $n$ | $s=0$, unrestricted | $s=0$, PPT | $s=0.35n^{1/4}$, unrestricted | $s=0.35n^{1/4}$, PPT |
|---|---|---|---|---|---|
| 1 of spin 3.5 | 21 | 2.630 | 2.630 | 1.908 | 1.908 |
| 2 of spin 2.5 | 23 | 2.447 | 2.343 | 1.898 | 1.845 |
| 3 of spin 2 | 24 | 2.381 | 2.246 | 1.828 | 1.692 |
| 4 of spin 1.5 | 20 | 2.368 | 2.212 | – | – |
| 5 of spin 1 | 13 | 2.325 | 2.169 | – | – |

The PPT value falls as groups are added, as expected. These sizes are far too small to test the asymptotic claim. With noise even the unrestricted value was below 2 here.

**End-to-end test of the mechanism.** NUMERICAL. I built the whole local model of steps 1 to 4 for three groups of spin 2, $\lambda=0.5$, $s^2=6$, with 900 random labels. $\varrho$ was put in bins of width one half before drawing $L$. Bob makes separate axis readings, along $z$ (setting 0) or the $xz$ diagonal (setting 1), and reports the sign of the sum. Alice reads $z$ or $x$. One shared $T_0$ served all four pairs.

| Alice, Bob | $H^2(P,Q)$ | $H^2(P,\text{product of marginals})$ |
|---|---|---|
| $z$, 0 | 0.0035 | 0.115 |
| $z$, 1 | 0.0011 | 0.047 |
| $x$, 0 | 0.0001 | 0 |
| $x$, 1 | 0.0010 | 0.047 |

The law of $L$ matched the maximally mixed law to $4\times10^{-5}$. The second moments of $\hat T$ were $\frac13I$ to $0.002$, for both settings.

**Reversal with larger spins.** For four groups of spin 1.5, 3 and 6 and six of spin 2, with random complete product measurements, Alice's law given labels and $b$ agreed between the two pictures to $H^2<10^{-24}$. The step from $D_a+sZ$ to $a\cdot T+sZ$ cost $H^2$ between 0.025 and 0.037 at $s^2=\sqrt n$, most labels being "bad" at these sizes.

These tests exercise the mechanism. They do not test the constants or the limit.

## A shorter proof (sketch, not checked by anyone)

**Main saving.** In the reversed picture $D$ is nearly linear in oscillator variables, and its components have commutator of size $\kappa$. So one spare oscillator with the opposite commutator makes them commute *exactly*. It adds independent noise of variance at most $|\vec\kappa_j|/2$ along any axis, where $\vec\kappa_j=\sum j_iv_i$. This only changes the width of Alice's Gaussian. The cost is $H^2\le C(\kappa_j/s^2)^2$. It replaces Lemmas 1 and 2 and the term $\kappa^2W/(|V|^2s^2)$, which is what makes elementary sign balancing fall just short (by a logarithm of $M$) at $s\sim n^{1/4}$ in the present route.

**Claim to prove.** If $k=o(n)$ and $s\ge c_0n^{1/4}$ then $K\to0$, uniformly as in Consequence 1.

1. Merge into a *fixed* number $M\le M_0$ of groups of size in $[h,3h]$, $h=\lceil n/M_0\rceil$. Let $n\to\infty$ first and $M_0\to\infty$ last. Take $\lambda=1/M$. Step 1 costs $C\lambda\sqrt M/c_0^2\le CM^{-1/2}/c_0^2$.
2. Reverse as in step 2, unchanged. Elementary signs are enough. Any $M$ vectors in $\mathbb R^3$ of length at most $r$ have a signed sum of length at most $\sqrt3r$. (Take a vertex of $\{x\in[-1,1]^M:\sum x_iV_i=0\}$. It has at most three fractional entries. Round them at random with the right means.) So $\kappa\le\sqrt3\max j_i$ and $\mathbb E\min(1,\kappa^2/n)\le C\ln M_0/M_0$. **Lemma 4 is not needed.**
3. On group $i$ let $\nu_i=j_i-v_i\cdot J^i$ and identify $|\nu\rangle$ with number states. With $(e_i,f_i,v_i)$ right-handed and $[x_i,p_i]=i$, replace $D_a$ by
$$
 X_a=a\cdot V+\sum_i\eta_i\sqrt{j_i}\,\big(a\cdot e_i\,x_i+a\cdot f_i\,p_i\big),\qquad [X_a,X_b]=i\,\vec\kappa_j\cdot(a\times b).
$$
 The error is of size $\nu+\nu^{3/2}/\sqrt j$ per group. $\nu$ is geometric with fixed $\lambda$. The kicks of Lemma 3 displace each oscillator by $O(n^{1/4}/s)=O(1)$. So the cost is $C(M,\lambda,c_0)/s^2\to0$.
4. Read $T_c=X_c+X'_c$ with the spare oscillator in its ground state. The $T_c$ commute, and no question enters. Cost $C\,\mathbb E\min(1,\kappa_j^2/s^4)$, where $|\vec\kappa_j-\vec\kappa|\le CM/\lambda$.
5. One law for all questions. $\hat T$ is uniform by isotropy. For the length use step 2 with the axis $a=\hat V$. It says that $\hat V\cdot D$ in the new picture has the law of $\hat V\cdot J^{\rm old}$. Both $|T|-\hat V\cdot T$ and $L-\hat V\cdot J^{\rm old}$ are of size (transverse square)$/|V|=O(1)$ as $n\to\infty$. So $|T|$ and $L$ can be coupled given the labels up to $o(s)$. (Comparing $X$ with $D$ needs a little extra noise $\sigma s$, with $\sigma\to0$ last.) Finish as in step 4 with $T_0=(L+\frac12)\hat T$.
6. At $s=c_0n^{1/4}$ the bound $B$ in (5) is a constant. Lemma 5 with $\gamma\to0$ ends the proof.

NUMERICAL support for steps 3 and 4, with random product measurements, $\lambda=0.5$, $s^2=\sqrt n$, 25 labels each. Alice's conditional laws were compared after noise.

| groups | $j$ | $H^2(D_a,X_a)$ | $H^2$ from the spare oscillator |
|---|---|---|---|
| 4 | 4 | 0.0073 | 0.0003 |
| 4 | 16 | 0.0017 | 0.0003 |
| 4 | 64 | 0.0005 | 0.0002 |
| 6 | 16 | 0.0013 | 0.0001 |

The first cost falls roughly as $1/j$.

**What is lost.** All rates: $e^{-cn/k}$, the logarithm in Consequence 2, and Consequences 3 and 4. Persistent violation would still need $k\ge c(\delta,c_0)n$.

**Same idea with rates.** Keeping Lemma 4(b) and $M\le A\ln n$, a power count suggests the same $e^{-cn/k}+n^{-1/6}$ with a possibly larger power of $\ln n$, still without Lemmas 1 and 2. CONJECTURE.

## Recommendation

Keep JOINT.md as the full quantitative proof, with fixes F1 to F8. If a paper leads with the $o(n)$ statement, write out the short proof and have a fresh referee read it. The quantitative version can then be an appendix. Do not swap the proofs before that.

## What remains open

- Can the shorter argument be written out in full, with uniform control when a group has very small spin and when $|V|$ is small?
- Does the spare-oscillator reading remove the $n^{-1/6}$ term with a better look than $e^{\lambda u\cdot J/2}$? The present trade is $\lambda\sqrt n/s^2$ against $1/(\lambda^2s^2)$, and the second part comes from the longitudinal fluctuation of each block.
- No explicit product measurement is known that shows a violation at $s\sim n^{1/4}$ for blocks of a fixed fraction, so the exponential is an upper bound only.
