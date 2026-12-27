# D50 · Adversarial check of the information bounds

27 December 2026. AI review of [PROOF.md](PROOF.md) and [SHARED.md](SHARED.md) at a031c1c. No specialist review.

**Assessment.** I found no counterexample or missing inequality in either argument for direct measurements on Bell pairs. I read the proposed proofs before rederiving their estimates. I also enumerated small paths independently. This checks the written arguments and makes no priority claim. The lower construction in SHARED uses F01, Theorem 10 as an input. I checked its stated parameters and their use here without re-refereeing that theorem.

## Main proof

### Frame, score and walk

After refinement, the Bell identity gives $p_{xy}(a,b)=d r_x(a)r_y(b)s^2$ with Bob's vectors conjugated. The frame identity normalises each answer transition, including on return steps. Dropping the extra outcome maps any refined local law to a local law, and the rearranged bounds have positive coefficient $t+2$ on $E$. The score derivative works on the support of $\mu p$ because a finite minimum requires $q_*>0$ there. Putting zero elsewhere avoids any division on unused settings. The product of the marginals is a single local competitor, so $M\ge E$.

For (3) I checked the phases before taking absolute values. With $\alpha=1/(t b_t)$, the matrix entry of $K$ has modulus $R(v|u) F^\alpha$. Bayes' rule gives the reversed multiplier for the adjoint in the weighted spaces. The sum $d^{-1}\sum_j\overline{h_j(u)}g_j(v)$ is $\langle f_v,f_u\rangle$, so the one-step trace average has the claimed sign and power of $s$. Cauchy–Schwarz applied to the two lists $(K^*h_j)_j$ and $(g_j)_j$ bounds its square by the mean squared norm of $K^*h_j$. The spectral measure averaged over the unit vectors $h_j$ has mass one. Jensen for $x^{t/2}$ gives the required even power, with equality at this step for $t=2$. Summing the two endpoint factors before the triangle inequality leaves precisely one endpoint modulus. This argument compares a constructed walk with a one-edge distribution. It never identifies repeated visits with repeated outcomes of one device.

For $L>0$, taking the expectation of the log likelihood ratio on the full path gives

$$
D_0=-k/2+\alpha\sum_i\mathbb E_P\log F_i-\log L .
$$

In particular, selecting a rare path changes $D_0$ as well as the edge marginals. All scores on the selected edges and the endpoint overlap are positive. If $L=0$, (3) suffices for (9).

### Locality and the two divergence estimates

For (5), fix the edge index in advance. The two local tables depend on the specified distribution $P$ and the respective local question. They can be filled before the actual questions are drawn. The exponential minima use the same clocks, and their joint mass at $z$ is obtained by integrating the probability of all other clocks exceeding both thresholds. The independent table of $c_z$ is still distributed as $r_z$ on agreement. The players always answer.

Write $T$ for the joint law of $(X,Y,Z,C,A,B)$ under $P$, and $Q'$ for the subprobability from agreement in the proof. On the support of $T$ both proposed masses of $z$ are positive, so $Q'>0$. Locality of the complete model and $F_i\ge0$ imply $\sum Q'F_i\le1$ even when the setting law under $T$ differs from $\mu$. Jensen applied to $Q'F_i/T$ gives $\mathbb E_T\log F_i\le D(T\Vert Q')$ with the unnormalised denominator. For the $Z$ term the excess over the two divergences is bounded by $\log\sum_{l_z>0}(p_z+q_z)\le1$. Factoring the two answers in order gives exactly the two conditional informations in (5). Normalising by the agreement probability would have lost a cost here.

For (6), under $R$ one can generate the entire question path first. Its law ignores $C$ given $Z$. The next question ignores $(W,A)$ given $X$. Hence the projected reference law is

$$
 \mu(X,Y)R(Z|X)r_Z(C)R(A|XW)\,d r_Y(B)s_i^2,
 \qquad s_i=s(U_i,U_{i+1}).
$$

Replacing the last factor by $r_Y(B)$ changes the divergence from $T$ by exactly $n+\mathbb E_P\log s_i^2\le n$. Projection costs at most $D_0$. The chain rule against the replacement gives the left side of (6) plus the three nonnegative terms

$$
D(P_{Z|XY}\Vert R_{Z|X})+
D(P_{A|XW}\Vert R_{A|XW})+
D(P_{B|Y}\Vert r_Y).
$$

Here and below conditional divergences average over the conditioning variables under $P$. At $i=0$, $Z=X$ and $A=C$ are identities and the corresponding reference kernels are point masses. On odd steps $\mu$ has its arguments reversed.

For (7), the last kernel of the projected reference on $(Z,Y,C,B,U_t)$ is $R(U_t|Y,B)$. Thus the divergence includes $D(P_{C|ZY}\Vert r_Z)$ and at least $I_P(ZC;U_t|YB)$ from the last kernel. The latter dominates $I_P(C;U_t|ZYB)$. On the other hand,

$$
\begin{aligned}
&D(P_{C|ZY}\Vert r_Z)+I_P(C;B|ZY)+I_P(C;U_t|ZYB)\\
&\qquad = n-k+D(P_{C|ZYBU_t}\Vert r^*),\qquad
r^*(c)=d r_Z(c)s((Z,c),U_t)^2 .
\end{aligned}
$$

The frame identity normalises $r^*$ for each endpoint, including when its setting equals $Z$. Subtraction gives (7) since $I_P(B;W|Y)\ge I_P(B;C|ZY)$. On the last edge $U_t=(Y,B)$, so the last conditional information vanishes. This also covers the second edge at $t=2$. Subtracting the lower bound from (6) removes precisely $I_P(B;W|Y)$ and leaves a cost at most $2D_0+k$.

### Averaging, entropy and wins

On projecting to the questions, each step of the divergence against the reference Markov chain includes the information between the past and the next question given the present. This pays for every forward term, with zero forward cost at step zero. Reverse minus forward sums to $I_P(Z;X_0)-I_P(Z;X_t)$. Only the support bound $\log m$ is available directly for $H_P(Z)$. No connectivity, mixing or independence of the two questions entered. Equations (4) and (8) leave $b_t\log L+k/t\le1+\log m/t$. The two Jensen terms for the optimal score are $E$ and $(t+1)(M-n)$, with the required sign.

The class mixture in §5 is legal since the model picks its class independently. The stronger intermediate bound involving $M_j$ is important. Averaging $M_j$ under the original class probabilities recovers $M$, and the mixture costs $H(J)$ once. Comparison with a geometric law of mean $H$ gives the stated bound, including the separate case $H=0$. Rearranging (2) gives the displayed limiting gap for fixed $t>C$. Writing $\Delta=n-E$, the choice of even $t$ just below $n/[4(\Delta+1)]$ leaves at least $n/2$ to be paid by $(H+1)/t$ for large $n$ when $\Delta=O(\log n)$ and $H<n^2$.

For (10), under the $V$-weighted target the mean of $1/s^2$ is at most $d\omega/w$ by comparison with the product law. Terms with $s=0$ can only increase the product-law bound. Convexity of $x^{-1/2}$ gives the claimed lower bound on $\mathbb E_{\mu p}sV$. Refining an answer does not change the game if the referee forgets the added label. Substitution gives the factor $3(t+1)$ and, for fixed even $t>C$, an exponent of at least $(1-C/t)n/[3(t+1)]+o(n)$ for $\log(1/w)$. The case $w=0$ needs no estimate.

### A failure test for replacing support by entropy in the game claim

The distinction after (10) matters. Here is a family where both input entropies are small and a quantum strategy wins with subexponentially small probability despite $\omega\le2^{-n+o(n)}$. It uses the Khot–Vishnoi game and the calculation in [Buhrman, Regev, Scarpa and de Wolf, Theorems 2.1 and 4.1–4.2](https://arxiv.org/pdf/1012.5043).

Take $n=k^2$ and $N=2^k$. With probability $2^{-k}$ play $k$ independent copies of their game of dimension $N$ with noise correlation $\rho=1/(2k-1)$ and require all wins. Otherwise give both players a fixed dummy question and reject. Each setting has entropy at most $1+2^{-k}kN=1+k$. The product quantum strategy wins with probability at least $2^{-k}\rho^{2k}=2^{-o(n)}$.

To allow arbitrary joint classical answers in the active branch, use the product of the $k$ Hadamard subgroups on the $kN$-bit cube. Its size is $D=N^k$. A deterministic labelling on either side selects one representative per product coset, giving indicator functions $A,B$ each of mean $1/D$. Shifting by a common subgroup element counts exactly one successful representative pair on a win and zero otherwise. Thus the conditional win probability is $D\langle A,T_\rho B\rangle$, with $T_\rho$ the independent bit noise operator. Cauchy–Schwarz after splitting the noise into two $T_{\sqrt\rho}$ operators and Theorem 2.1 give

$$
 D\langle A,T_\rho B\rangle\le D\|A\|_{1+\rho}\|B\|_{1+\rho}
 =D^{-(1-\rho)/(1+\rho)}=2^{-k^2+k}.
$$

The active probability brings this down to $2^{-n}$. This calculation avoids assuming multiplicativity of classical values. It challenges only the proposed substitution of Shannon entropy for support in the rare-win conclusion.

## Separate check of SHARED

**Mutual information.** In the reference walk each edge satisfies detailed balance between the two vertex measures. Multiplying along an even path cancels the intermediate marginal weights and yields the same reverse path probability. The endpoint factor is symmetric, and the Alice–Bob order in every score survives reversal. The tilted law therefore has equal first and last expected log scores, including when $t=2$. Only the left side of (5) needs this symmetry. The initial vertex in the right side stays fixed.

Write $f_i=I_P(Z;X_{i+1}|X_i)$ and $g_i=I_P(Z;X_i|X_{i+1})$. Then

$$
\begin{aligned}
 \sum_{i=1}^{t-1}(f_i+g_i)
 &=2\sum_{i=1}^{t-1}f_i+I_P(Z;X_1)-I_P(Z;X_t)\\
 &\le 2(D_0-D_1)+D_1+r.
\end{aligned}
$$

The reference initial pair costs $D_1$ before the forward terms. The product comparison costs at most $D_1+r$ and contains the mutual information plus two marginal divergences. Adding one more copy of the nonnegative final summand costs at most the entire sum again. This proves the claimed $4D_0+2r$ bound even for $t=2$. With $b_t=2+4/t$ the cancellation leaves the coefficient $t+2$ in (A).

For the classes of information density, $-u\log_2 u\le1/(e\ln 2)$ on $0\le u\le1$ gives the required bound on the negative part when integrated against the product law. The original product law still dominates the conditional class law up to $2^{j+1}/p_j$. An actual player need not be able to compute the class from a single question. The independent mixture and linear averaging of $M_j$ give (S) with the stated constants. I checked the rearrangement to the fixed-$t$ gap, the order $n^2/\log n$ at logarithmic loss and the data-processing bound for a discrete seed that renders the questions conditionally independent.

**Conditional entropies.** I checked the edge sampling argument against the stated F01 game and [Dinitz, Kortsarz and Raz, Lemma 2.1](https://arxiv.org/pdf/1203.0224). The latter samples edges independently on a regular graph. Here the proof supplies the needed estimates separately for sampling with replacement. F01's uniform translate gives $m=2^d/d$ uniform questions per side and exactly $d$ legal replies per question. The hidden choices can be averaged into the fixed acceptance function $v$. The players must see only their questions.

At $N=md/8$, the union bound on occurrence counts is $(2/d)(e/4)^d$. Repetitions only reduce the number of distinct partners. The exponential moment bound for scores in $[0,1]$ applies to each deterministic strategy, and the union probability is at most $\exp((2\ln 2-8)mn)$ for large $n$. It covers strategies chosen after seeing the public list. The failure probability $n^2/(4N)$ for the fixed quantum strategy also vanishes. These three bounds need no mutual independence. Binary data processing then gives the stated lower bound on $E$ using the same acceptance channel in both models. The local guessing argument of D45 gives the matching leading lower bound on each conditional entropy. This establishes existence without shortening the two full question lists.

## Additional numerical checks

I enumerated all paths for 96 small cases, 24 for each combination of $t=2,4$ and the two choices of $b_t$. Each used a qubit pair, three questions per side, three outcomes per question and a score normalised by optimising over deterministic local replies. Cases included disconnected support, diagonal and highly skewed question laws, duplicate rays, complex nonprojective frames, zero overlaps and zero scores. I computed marginal entropies from the path weights, checked (3)–(9), reversal and the forward information cost, and checked (10) with the main exponent and the reweighted sum with the shared-information exponent. No inequality failed at tolerance $2\times10^{-10}$. The absolute residuals for (4), reversal of expected log scores and telescoping were below $10^{-13}$. These were floating-point spot checks in a temporary calculation. They do not certify the general bounds or optimise the KL distance.
