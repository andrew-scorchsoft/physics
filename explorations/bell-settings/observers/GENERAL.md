# Which totals stay quantum? A corrected commutator law

D122 · Working proofs · 27 December 2026. AI-assisted, no specialist review. A first referee checked the main proofs. A second referee ([REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md)) checked every passage rewritten afterwards and found them correct. Three clarifying sentences it suggested are added. See [Status](#status).

## Short answer

The proposed law was: the critical growth of the noise is set by the typical size of the commutator of Alice's totals. That size always gives a valid **upper bound** on the critical growth. As a characterisation the law is **FALSE**, because the bound is often not attained. When all mean commutators vanish, what matters is the commutators of those of Alice's questions that Bob can predict perfectly.

A question must be predictable **as a whole**. It is not enough that part of it is. Example: replace each pair by white noise at a fixed rate and tell Bob which pairs were replaced. On the good pairs he predicts every spin question, and these do not commute. But no whole question is predictable, and the evidence vanishes for every growing noise.

| Alice's questions on the shared state | Noise that removes all evidence | Persistent violation known at |
|---|---|---|
| any | $s\gg n^{1/2}$ | not in general |
| some mean commutator is nonzero | $s\gg n^{1/2}$ | $s=c\,n^{1/2}$ for some states, not all |
| mean commutators vanish, two perfectly mirrored questions do not commute | $s\gg n^{1/4}$ | $s=c\,n^{1/4}$, always |
| mean commutators vanish, all perfectly mirrored questions commute | $s\to\infty$, however slowly | $s=O(1)$ for some states |

Here "mirrored" means perfectly predictable by Bob, as defined below. The table is about growth rates, for a fixed state and a fixed finite question list.

The last row kills the simple law. For partially entangled pairs with counts along $x$ and $z$, the commutator is $-iJ_y$, of typical size $\sqrt n/2$. Yet any growing noise removes the evidence.

These are statements about one readout. They do not say that the pairs have become classical.

## Setting

$\rho_{AB}$ is a fixed finite-dimensional state, with $n$ independent copies. Alice has $M$ questions. For question $x$ she reads $A_x+N$, where $A_x=\sum_i a_x^{(i)}$ and $N\sim N(0,s^2)$. Subtract means, so $\langle a_x\rangle=0$. Bob makes any joint measurement on his $n$ halves, with any number of questions. The question law is independent of everything else. $K$ is the infimum over local models of the question-averaged relative entropy of the full record, as in [SPIN](../counts/SPIN.md). Constants $C$ depend on $\rho_{AB}$, the $a_x$ and $M$, never on $n$, $s$ or Bob.

Let $|\psi\rangle_{ABE}$ purify $\rho_{AB}$.

**Mirrored questions.** Call $x$ mirrored if there is a Hermitian $b$ on Bob's side with $(a_x-b)\rho_{AB}=0$. Bob can then predict Alice's sharp answer with certainty. Let $X_c$ be the set of mirrored questions.

**Lemma 0. PROVED.** $x$ is mirrored exactly when $[a_x\otimes1_E,\rho_{AE}]=0$.

This is **KNOWN in substance**. [Herbut and Damnjanović](https://arxiv.org/abs/quant-ph/0004085) call such pairs *twin observables*. Their equation (2), $A_+\rho=A_-\rho$, is our definition, for mixed states too, and their section 3 shows that a nonsingular $\rho$ has only trivial twins. [Bény, Kempf and Kribs](https://arxiv.org/abs/0705.1574) identify the observables whose information reaches one output of an interaction as those commuting with the range of the other output's dual map (discussion after Theorem 9). Lemma 0 is the version for a fixed state. We opened both papers.

*Proof.* If $a\psi=b\psi$ then $a\rho_{AE}=\mathrm{tr}_B\,b\psi\psi^\dagger=\mathrm{tr}_B\,\psi\psi^\dagger b=\rho_{AE}a$. Conversely, use the Schmidt form $\psi=\sum\sqrt{\lambda_i}\,e_if_i$ for the cut $AE|B$. If $a$ commutes with $\rho_{AE}$ it only connects equal $\lambda_i$, so $b_{ik}=a_{ki}$ on the support is Hermitian and satisfies $b\psi=a\psi$. Finally $(a-b)\psi=0$ is the same as $(a-b)\rho_{AB}=0$. ∎

Tracing out $E$, a mirrored $a_x$ commutes with $\rho_A$. For pure $\rho_{AB}$ the converse also holds. For mixed states it usually fails: two-qubit isotropic states with visibility below one have no nontrivial mirrored question.

## Theorem 1. PROVED (upper bounds)

1. If $s/\sqrt n\to\infty$ then $K\to0$.
2. If $\mathrm{tr}\,\rho_A[a_x,a_y]=0$ for all $x,y$ and $s/n^{1/4}\to\infty$, then $K\to0$.
3. If also $[a_x,a_y]\rho_A=0$ for all $x,y\in X_c$, then $K\to0$ for every $s\to\infty$.

All three are uniform over Bob. In part 2 the hypothesis only bites between two unmirrored questions, since a mirrored $a_x$ commutes with $\rho_A$ and its mean commutators vanish by themselves.

**The local models are local hidden state models.** Alice's side is measured once, before the question is known, and Bob simply holds the resulting state. This is true of the parent measurement below, of the reference model $R$ and of the qubit models later. So the upper bounds exclude steering of Bob by Alice as well as Bell violations.

**The constants matter.** In part 3, $C$ grows without limit as a question comes close to being mirrored, roughly like $1/\|[\rho_{AE},a_x]\|_2^2$. A nearly perfect pair behaves like a perfect one up to a sample size that grows with its quality.

The proof uses four steps.

### Step 1. Small vector distance gives small relative entropy

Write $H^2(p,q)=\int(\sqrt p-\sqrt q)^2$. If $p\le\Lambda q$ with $\Lambda\ge1$, then in nats
$$D(p\Vert q)\le(2+\ln\Lambda)\,H^2(p,q).$$
With $u=\sqrt{p/q}$ this is the pointwise claim $2u^2\ln u-u^2+1\le(2+\ln\Lambda)(u-1)^2$. For $u\ge1$ it suffices that $\ln u\le(u-1)(3u-1)/(4u-2)$. Both sides vanish at $1$, and the derivative of the right minus the left is $(u-1)^2(3u-1)/[u(2u-1)^2]\ge0$. For $u\le1$ we need $h=3u^2-4u+1-2u^2\ln u\ge0$. Here $h(1)=0$ and $h'=4(u-1-u\ln u)\le0$.

Let $P$ be the true law and $Q$ a local law with $H^2(P_x,Q_x)\le\eta^2\le1$ for each $x$. Let $R$ be the local model that draws a guess $x'$ uniformly from the $M$ questions, actually measures $A_{x'}$ with its noise, and lets Alice output that value (she outputs anything if $x\ne x'$). Then $P_x\le M R_x$. Use $(1-\eta^2)Q+\eta^2R$. Convexity gives $H^2\le3\eta^2$, so
$$K\le\frac{3\eta^2(2+\ln(M/\eta^2))}{\ln2}\ \text{bits}.$$
So it is enough to make $\eta\to0$. If both laws come from reading the same pointer after isometries $V,V'$ on the same input, then $H^2\le\|(V-V')\Psi\|^2$, because the classical affinity is at least the real part of the overlap.

### Step 2. The parent measurement

Couple Gaussian pointers in succession: pointer $x$ has position variance $s_x^2$ and shifts by $A_x$. The unitary is $U_x=e^{-ip_xA_x}$. The momenta commute with everything, so they act as random numbers $p_x\sim N(0,1/4s_x^2)$. All pointers are read. This is one measurement, made before the questions are known. Alice returns the pointer she is asked for.

Later couplings do not affect pointer $x$. For pointer $x$ the true law may also be written with the earlier couplings $U_<$ applied afterwards. So
$$\eta_x^2\le\mathbb E_p\|(U_xU_<-U_<U_x)\psi^{\otimes n}\|^2=\mathbb E_p\|(v^{\otimes n}-1)\psi^{\otimes n}\|^2,\qquad v=u_x^\dagger u_<^\dagger u_xu_<,$$
where lower case means one copy. Expanding $v^{\otimes n}-1$ as a telescoping sum gives
$$\|(v^{\otimes n}-1)\psi^{\otimes n}\|^2\le n\langle|v-1|^2\rangle+n(n-1)\,|1-\langle v\rangle|^2 .\tag{1}$$

**Part 1.** Take every $s_x=s$. Then $\|v-1\|\le C|p|^2$, so $\eta^2\le C n^2/s^4$. ∎

### Step 3. Unmirrored questions are blurred for free

**Lemma 1. PROVED.** If $x\notin X_c$ there are $C,\kappa>0$ such that for all $\sigma\ge s$, and all Bob measurements, the laws with noise $s$ and $\sigma$ satisfy $H^2\le C(\sigma^2/n+e^{-\kappa s^2})$.

*Proof.* Since $[a_x,\rho_{AE}]\ne0$, some Hermitian $g$ on $AE$ has $i\langle[a_x,g]\rangle=1$. Put $m(\lambda)=\langle e^{i\lambda a_x}g\,e^{-i\lambda a_x}\rangle$. Then $m'(0)=1$, so there are $\lambda_0>0$ and a bounded Lipschitz function $h$ with $h(m(\lambda))=\lambda$ for $|\lambda|\le\lambda_0$. After the coupling $e^{-i\lambda A_x}$ the average $S(g)/n=\frac1n\sum g^{(i)}$ has mean $m(\lambda)$ and standard deviation at most $\|g\|/\sqrt n$. Apply $W_\zeta=e^{i\zeta h(S(g)/n)}$. For $|\lambda|\le\lambda_0$,
$$\|(W_\zeta-e^{i\zeta\lambda})e^{-i\lambda A_x}\psi^{\otimes n}\|\le C|\zeta|/\sqrt n .$$
$W_\zeta$ acts only on $A$ and $E$, so it cannot change the joint law of the pointer and Bob. The phase $e^{i\zeta\lambda}$ shifts the pointer by $\zeta$. Since $\lambda\sim N(0,1/4s^2)$, a shift by $\zeta$ costs $H^2\le C(\zeta^2/n+e^{-\kappa s^2})$. Average over $\zeta\sim N(0,\sigma^2-s^2)$ and use convexity. ∎

In words: measuring $A_x$ leaves a record of the kick in the system or its environment. Bob therefore never sees fine detail in $A_x$ below the scale $\sqrt n$.

### Step 4. Finish

Let $\sigma=\max(s,\delta\sqrt n)$, with small $\delta$. Couple the mirrored questions first, with pointer width $s$. Then couple the others with width $\sigma$, comparing them with their own law at noise $\sigma$. Lemma 1 pays for the replacement.

*Mirrored $x$.* All the operators in $v$ commute with $\rho_A$, which is tracial on the algebra they generate. Write $v=e^{i\ell}$ for small $p$. By the Baker–Campbell–Hausdorff series $\ell$ is a sum of commutators, so $\langle\ell\rangle=0$ exactly, and $\|\ell\|\le Cp^2$. Hence $|1-\langle v\rangle|\le Cp^4$, and (1) gives $\eta^2\le C(n/s^4+n^2/s^8)$. In part 3, $v\psi=\psi$ and the cost is zero.

*Other $x$.* Split the reordering into two moves.

First pass $u_x$ through the earlier unmirrored couplings. These sit after the mirrored couplings, which rotate Alice's copy by a unitary commuting with $\rho_A$. The state on $A$ is unchanged, so they can be ignored. Now all momenta are of order $1/\sigma$. The second-order mean is a mean commutator, which vanishes. So (1) costs $C(n/\sigma^4+n^2/\sigma^6)\le C(\delta^{-4}n^{-1}+\delta^{-6}n^{-1})$.

Then pass $u_x$ through the mirrored block $u_c$. Put $a'=u_c^\dagger a_xu_c$. Then $\langle a'\rangle=\langle a_x\rangle$ **exactly**, and $\|a'-a_x\|\le C|p_c|$. So
$$|1-\langle e^{ip_xa_x}e^{-ip_xa'}\rangle|\le C p_x^2|p_c| .$$
With $p_x\sim1/\sigma$ and $p_c\sim1/s$, (1) costs $C(\delta^{-2}s^{-2}+\delta^{-4}s^{-2})$.

Lemma 1 costs $C(\delta^2+e^{-\kappa s^2})$. Send $n\to\infty$ and then $\delta\to0$. ∎

## Theorem 2. PROVED (the fourth root is attained whenever part 3 fails)

Suppose two mirrored questions $a,a'$ have $V=\mathrm{tr}\,\rho_A|[a,a']|^2>0$. For any $0\le s\le0.05\,(4nV)^{1/4}$, a two-setting CHSH test has limiting inferior value above $2.10$. This holds for mixed $\rho_{AB}$ too.

*Proof.* Follow [SPIN](../counts/SPIN.md) with $t=(4/nV)^{1/4}$, $A=f(t\sum a^{(i)})$, $B=f(t\sum a'^{(i)})$ and $f=\mathrm{sign}\cos$. Mirroring passes to functions and, with reversed order, to products. The polynomials $D_\pm$ are unchanged by reversal, so Bob can measure their mirrors. $\rho_A$ replaces the trace and is tracial on the algebra generated by $a,a'$. The one-copy average of $u^kv^lu^hv^q$ is $1-\tfrac12t^2\mathrm{Var}((k+h)a+(l+q)a')+O(t^3)$. The variance is positive unless both sums vanish, because $a,a',1$ are independent on the support. As $nt^2\to\infty$, only the group commutators survive. For these the logarithm has zero mean and leading term of size $klt^2[a,a']$. The average is $1-\tfrac12k^2l^2t^4V+O(t^5)$, with $n$th power tending to $e^{-2k^2l^2}$. SPIN used a symmetry between its two axes. Here there is none, so treat the halves separately. Since $A^2=B^2=1$, the score is $S=\frac12(S_a+S_{a'})$ with $S_a=(9r_a-u_a)/4$, where $r_a$ and $u_a$ are the averages of $\bar AA$ and $\bar ABAB$, and $\bar A$ is the noisy version of $A$. $S_{a'}$ is the same with $A$ and $B$ exchanged. Each limit depends only on the Fourier weights of $f$, the noise $ts\le0.1$ and $e^{-2k^2l^2}$, which is symmetric in $k,l$. So SPIN's bound $S>2.10$ holds for each half, and for their mean. ∎

For spin counts on Bell pairs $V=1/4$, which returns SPIN's $0.05\,n^{1/4}$.

**The division.** Fix $\rho_{AB}$, fix a finite list of Alice's questions with all mean commutators zero, and keep a fixed positive weight on each question. Bob's questions are chosen for the test. Then Theorems 1 and 2 settle which growth rates of the noise allow evidence to persist. If two mirrored questions fail to commute on the support of $\rho_A$, evidence persists at $s=c\,n^{1/4}$ for small $c$ and vanishes when $s\gg n^{1/4}$. Otherwise it vanishes for every $s\to\infty$. This says nothing about $s=Cn^{1/4}$ at large fixed $C$, about bounded noise, or about states and question laws that change with $n$.

**Pair noise.** Take isotropic pairs with fixed visibility below one, or any $\rho_{AB}$ of full rank, with vanishing mean commutators. There are no nontrivial mirrored questions, so part 3 applies and there is no fourth-root window. This does **not** hold for every imperfection. Errors that Bob can identify and undo leave the questions mirrored and keep the $n^{1/4}$ scale. Known Pauli errors are one case. Alice's particles lost with Bob told which are another. See [ERRORS](ERRORS.md), section 5.

## What the window needs, as a statement about entanglement

**Corollary. PROVED from Theorems 1 and 2.** First derived in [REVIEW-GENERAL](REVIEW-GENERAL.md), rewritten here, checked in [REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md). We re-derived it and sharpened the wording. Keep the assumptions of the division above. Then the fourth-root window exists exactly when both of these hold:

- Bob can, without error, turn each pair into a known mixture of blocks $k$, with probability $p_k$, where block $k$ holds an exact maximally entangled state $\Phi_{d_k}$ and he knows $k$.
- Two of Alice's questions act as $\bigoplus_ka_k\otimes1$ and $\bigoplus_ka'_k\otimes1$ on these blocks, and $[a_k,a'_k]\ne0$ for some $k$ with $p_k>0$. Such a block has $d_k\ge2$.

With a single block of $d=1$ the first condition always holds. The content is in the second.

*Proof.* The operators on the support of $\rho_A$ that commute with $\rho_{AE}$ form a $*$-algebra. In a suitable basis it is $\bigoplus_kM_{d_k}\otimes1$. As $\rho_{AE}$ commutes with it, $\rho_{AE}=\bigoplus_kp_k(1_{d_k}/d_k)\otimes\sigma_k$. One purification is $\sum_k\sqrt{p_k}\,|k\rangle|\Phi_{d_k}\rangle|\sigma_k\rangle$, with $k$, half of $\Phi_{d_k}$ and the purifier of $\sigma_k$ held by Bob. All purifications on Bob's side differ by an isometry there, so he can reach it without error. By Lemma 0 the mirrored questions are exactly those of the form $\bigoplus_ka_k\otimes1$. Two of them fail to commute exactly when they do so in some block. Apply Theorems 1 and 2. Perfect prediction by any measurement of Bob's already gives a Hermitian mirror: from $\langle\Pi_j\otimes F_{j'}\rangle=0$ for $j\ne j'$ one gets $(\Pi_j\otimes1)\psi=(1\otimes F_j)\psi$. Conversely, if Bob can reach such a form, both questions are mirrored and do not commute, so Theorem 2 applies. ∎

**A point of wording.** The referee's version can be read as saying that every pair must yield entanglement of dimension at least two. That is not needed. When Alice loses 30% of her particles and Bob is told, the lost pairs are blocks with $d_k=1$ and the window survives. What is needed is that both questions are predictable in *every* block, and clash in at least one.

**Our check.** Section 8 of [check_general.py](check_general.py) computes the algebra directly from $\rho_{AE}$ for the states below. It then asks whether the algebra contains two noncommuting questions, and tests the maximally entangled form through the correlations $\langle a\otimes\tilde b\rangle$ of mirrored observables. A random state built from blocks $d_k=1,2,3$, hidden by random unitaries, returned the expected dimension $1+4+9=14$.

| State | Dimension of the algebra | Window for spin counts |
|---|---|---|
| perfect pairs | 4 | yes |
| visibility 0.99 | 1 | no |
| 1% replaced by white noise, Bob told | 1 | no |
| Pauli error on 30%, Bob told | 4 | yes |
| dephased along $z$ | 2 | no |
| 30% of Alice's particles lost, Bob told | 5 | yes |
| the same, Bob not told | 1 | no |

## Qubit pairs: the same source, three different answers

Take $\cos t|00\rangle+\sin t|11\rangle$ with $0<t<\pi/4$, and spin counts $J_a$. Write $r=\cos2t$ for the length of Alice's Bloch vector. The upper bounds below use only $\rho_A$.

### Finite-size bound for all axes at once. PROVED

$$K\le\frac{\mathbb E(j+1)^2}{4s^4\ln2}\le\frac{\tfrac34n+\tfrac14n(n-1)r^2+1+\sqrt{\tfrac34n+\tfrac14n(n-1)r^2}}{4s^4\ln2}.$$

*Proof.* Measure the total spin $j$ and the coherent direction $u$. For each axis the effect for $z=a\cdot u$ is diagonal in $J_a$, whatever the state. So the local law is the true record $(j,m,B)$ with $m$ replaced by $(j+1)z$, where $(1+z)/2\sim\mathrm{Beta}(j+m+1,j-m+1)$. The conditional estimate in [BLIND](../counts/BLIND.md) bounds the cost at fixed $j,m$ by $(j+1)^2/4s^4$ nats. Only $\mathbb E\,j(j+1)=\tfrac34n+\tfrac14n(n-1)r^2$ depends on the state. ∎

**Sharper constant. PROVED.** If $r>0$ is fixed and $\liminf s^2/(nr)>\tfrac14$, then $K\to0$, uniformly over all axes. The coherent direction already supplies noise of variance about $j/2\approx nr/4$, so Alice adds only the remainder. On blocks with $(j+1)/2s^2\le\varrho<1$ BLIND's second estimate gives a cost tending to zero uniformly. The other blocks have vanishing probability and bounded cost. In the limiting model the commutator of $J_x/\sqrt n$ and $J_y/\sqrt n$ is $ir/2$, and $nr/4$ is exactly the minimum equal noise of a coherent-state joint measurement of $x$ and $y$. It is not shown to be the Bell threshold, and we have not opened a source for its necessity as a joint-measurability threshold.

### Counts along $x$ and $y$: square-root noise can survive

**PROVED.** Let $F(y)=\frac8{\pi^2}\sum_{k\ \rm odd}k^{-2}e^{-k^2y}$. For fixed $t<\pi/4$ and $s=c\sqrt n$ there is a CHSH test with
$$\lim S_n\ge2\sqrt2\,F\!\left(\pi\Big[\tfrac12\tan(\tfrac\pi4-t)+\frac{c^2}{\cos2t}\Big]\right).$$
This exceeds 2 exactly when the square bracket is below $0.0529$. At small $c$ that covers $\cos2t<0.209$.

*Proof.* Put $q=J_x\sqrt{2/(nr)}$ and $p=J_y\sqrt{2/(nr)}$. Alice bins both with square waves of period $2\sqrt\pi$, giving sharp involutions $A,B$. Products of fluctuation exponentials have explicit $n$th-power averages, which converge to those of a mode with $[q,p]=i$ and variance $1/(2r)$. Allow a phase in each rule: $A=\mathrm{sign}\cos(\sqrt\pi q+\alpha)$ and $B=\mathrm{sign}\cos(\sqrt\pi p+\beta)$. In the limit, shifting $q$ by an odd multiple of $\sqrt\pi$ flips $A$ for every $\alpha$, so $AB=-BA$ still. Replacing the square waves by Fejér polynomials (the limit laws have no atoms) gives $\|(AB+BA)\psi\|\to0$. Bob measures $T_\pm=(A^T\pm B^T)/\sqrt2$ cut off at $\pm1$. The cut-off changes nothing in the limit, because $|{\rm clip}(x)-x|\le|x^2-1|$ and $\|(T_\pm^2-1)\psi\|\to0$. The score becomes $\sqrt2(E_A(\alpha)+E_B(\beta))$, where $E_A$ and $E_B$ are the correlations with Bob's mirrors. The variance of $J_x-J_x^T$ is $n(1-\sin2t)/2$, and $(1-\sin2t)/\cos2t=\tan(\pi/4-t)$. The detector adds $c^2/\cos2t$ in the same units. Expand both sign functions in Fourier modes $k$ and $l$. The mode pair carries the phase $e^{i(k+l)\alpha}$, and pairs with $k+l\ne0$ need not vanish, because $q$ has finite variance. Average over $\alpha$, and likewise over $\beta$. Only $l=-k$ survives, and the averages of $E_A$ and $E_B$ both equal $F$ at the stated argument. So some fixed $\alpha,\beta$ do at least as well. ∎

So partially entangled pairs can tolerate far more count noise than maximally entangled ones: order $\sqrt n$ against $n^{1/4}$.

**But not every partially entangled pair is shown to do so. NUMERICAL.** An alternating search over all two-outcome binnings, with Bob's best response, gave for the limiting state:

| $\cos2t$ | best $S$, no noise | best $S$ at $s^2=0.0225\,nr$ | best $S$ at $s^2=0.09\,nr$ |
|---|---|---|---|
| 0.7 | 2.0000 | 2.0000 | 2.0000 |
| 0.5 | 2.0011 | 2.0000 | 2.0000 |
| 0.3 | 2.114 | 2.029 | 2.0000 |
| 0.2 | 2.211 | 2.096 | 2.0000 |
| 0.1 | 2.390 | not run | not run |

Read the entries as lower values. Both this search and the referee's second code find local optima. The second code gave, for no noise and then $s^2=0.0225\,nr$: $2.0005,2.0000$ at $0.5$, $2.106,2.026$ at $0.3$ and $2.213,2.079$ at $0.2$.

The gap shrinks to $5\times10^{-10}$ near $\tan^2t=0.25$. We found no violation at $\tan^2t=0.20$ or below. For $\tan^2t\le0.10$ no violation of a stronger sufficient test for a local model was found either, for any two-outcome measurements by Bob. "Less entanglement, more robust" is therefore a window near maximal entanglement, not a monotone rule. This search can miss violations, and it does not cover tests with more than two outcomes.

**Plateau. PROVED.** The evidence for $x,y$ is asymptotically the same for every noise with $1\ll s\ll\sqrt n$.

*Proof.* Take $s<\sigma$ in this range, with laws $P,P'$ and evidence $K,K'$. More noise is local processing, so $K'\le K$. Lemma 1 gives $H(P_x,P'_x)\to0$, but closeness in $H$ alone does not control an infimum of relative entropies. Let $Q'$ be within $\varepsilon$ of optimal for $P'$, and let $R,R'$ be the reference models of Step 1 for the two noises. Use $Q''=(1-\varepsilon)Q'+\frac\varepsilon2(R+R')$. Then $P$ and $P'$ are both at most $(2M/\varepsilon)Q''$. On ratios in $[0,2M/\varepsilon]$ the function $u\ln u$ is uniformly continuous; take a concave modulus $\omega$, so by Jensen the difference is at most $\omega(\int|P-P'|)\le\omega(2H)$. So at fixed $\varepsilon$, uniformly over Bob, $D(P\Vert Q'')-D(P'\Vert Q'')\to0$. Also $D(P'\Vert Q'')\le D(P'\Vert Q')-\log_2(1-\varepsilon)$. So $\limsup(K-K')\le\varepsilon-\log_2(1-\varepsilon)$ for every $\varepsilon$. ∎

### Counts along $x$ and $z$: constant noise is enough

**PROVED.** For every $n$ and $s$, and every $\rho_{AB}$ whose Alice marginal has Bloch length $r>0$ along $z$,
$$K\le\frac{1-r}{4r^2s^2\ln2}.$$

*Proof.* $j$ commutes with $J_x$. The local model measures both and shares the results. For $x$ Alice returns $J_x$ plus noise, which is exact. For $z$ she returns $j$ plus noise. $j$ also commutes with $J_z$, so the true $z$ record can be coupled to $j$ with Bob's answer unchanged. Given $j$, $j-J_z$ is a truncated geometric variable of ratio $\xi=(1-r)/(1+r)$. Its second moment is at most $\xi(1+\xi)/(1-\xi)^2=(1-r)/2r^2$. Divide by $2s^2\ln2$. ∎

**The constant scale is real. PROVED.** For odd $n$ use the parity $\mathrm{sign}\cos\pi(Y-n/2)$ for $z$ and the sign of the count for $x$. The sharp versions anticommute exactly. For fixed $s$ this gives
$$\lim S_n=2\sqrt{e(s)^2+(4t/\pi)^2},\qquad e(s)=\mathbb E\,\mathrm{sign}\cos(\pi sZ),$$
with $Z$ standard normal. The sign correlation is $\frac2\pi\arcsin(\sin2t)=4t/\pi$ by the central limit theorem. Any $0<t\le\pi/4$ violates at small enough $s$. The value is $2.141$ at $t=0.3$, $s=0$, and this test survives to $s\approx0.24$ there.

The picture is simple. In a polarised sample $J_z=j-N$, where $N$ is a small excitation number and $j$ is classical. A blurred $J_z$ only shows $j$, which disturbs nothing.

## Crossover near maximal entanglement

Let $r_n=\cos2t_n\to0$.

**Counts along $x,y$. PROVED.** The critical scale is $(n+n^2r_n^2)^{1/4}$. The finite-size bound above gives $K\to0$ once $s$ is much larger. For $s\le0.05\,(n+n^2r_n^2)^{1/4}$ a CHSH test has limiting inferior value above $2.03$.

*Proof of the second part.* Use SPIN's test with $\tau_n=2(n+n^2r_n^2)^{-1/4}$ in place of its $t$.

- *Mirroring.* $\|[\sqrt{\rho^{\otimes n}},e^{ik\tau_nJ_x}]\|_2^2\le\tfrac12nk^2\tau_n^2(1-\sin2t_n)\le Ck^2r_n\to0$, so Bob's transposed cubic works.
- *Vanishing terms.* $n\tau_n^2\to\infty$, so averages with unequal frequencies vanish.
- *Surviving terms.* The group commutators tend to $e^{ikl\Phi-k^2l^2\Sigma^2/2}$ with $\Phi=n\tau_n^2r_n/2$, $\Sigma^2=n\tau_n^4/4$ and $\Phi^2+\Sigma^2=4$.
- *Bound.* $\cos\Phi\,e^{-\Sigma^2/2}\le e^{-(\Phi^2+\Sigma^2)/2}=e^{-2}$ for $0\le\Phi\le2$. The frequencies $k,l=\pm1$ carry weight $8/\pi^2$ each way. So SPIN's $u\le0.432\,r_{\rm SPIN}$, where $r_{\rm SPIN}\ge0.949$ at $\tau_ns\le0.1$. The score is at least $0.949(9-0.432)/4>2.03$. ∎

**Convergence is very slow.** At $s=0$ and $\sqrt n\cos2t=3$ the referee's exact values for this test are $1.847$, $1.978$ and $2.028$ at $n=301$, $1201$ and $2401$, against a limit of $2.288$. At the largest noise allowed the test is still below $2$ at $n=1201$ for $\sqrt n\cos2t=1$ and $3$. Also $0.05\,n^{1/4}$ is less than one count until $n=160{,}000$. These are statements about large $n$ only.

The scale changes from $n^{1/4}$ to $n^{1/2}r_n^{1/2}$ at $r_n\sim n^{-1/2}$, as proposed.

**Counts along $x,z$.** $K\to0$ when $s\gg\min(n^{1/4},1/r_n)$. **PROVED:** the bound $(1-r)/(4r^2s^2\ln 2)$ covers $r_n\ge n^{-1/4}$. Below that, use the parent of Step 2. The mean of $v$ has imaginary part of order $r_np^3$, costing $n^2r_n^2/s^6$ besides $n/s^4$ and $n^2/s^8$. For $r_n\ll n^{-1/4}$ the test above works at $s=c\,n^{1/4}$, since $\sqrt n\,r_n^2$ and $n^{1/4}r_n$ both vanish. **CONJECTURE:** for $n^{-1/4}\ll r_n\ll1$ a violation persists at $s=c/r_n$.

## What limits the scope

- **A nonzero mean commutator is not enough for a violation.** Take $\rho_A\otimes\rho_B$ with polarised $\rho_A$. The mean commutator is of order $n$ and $K=0$. The square-root line of the table is a bound, attained by some states.
- **A large commutator may be invisible.** Counts along $x,z$ on partially entangled pairs are the example. So are counts on isotropic pairs of visibility below one, by Theorem 1(3).
- **Exact and nearly exact counts are not covered.** All upper bounds need $s\to\infty$. Parity can survive at bounded noise, as shown above.
- **The number of Alice's questions is fixed** in Theorem 1. The qubit bounds cover all axes at once.
- **Copies are independent.** The later correlated-source results do not contradict this.
- **Bob is unrestricted.** He keeps coherent control of all $n$ halves.

## Compared with macroscopic locality

[Navascués and Wunderlich](https://arxiv.org/pdf/0907.0372), sections I to IV, have both parties apply the same microscopic interaction to every particle and read intensities to order $\sqrt N$. Their covariance argument then gives one joint Gaussian for all settings on both sides. We opened the text. That argument needs Bob's record to be Gaussian too. Here Bob is unrestricted, so square-root noise on Alice alone does not force locality: the $x,y$ result above is an explicit violation from independent pairs. There is no conflict.

[Gallego and Dakić](https://arxiv.org/pdf/2104.03988), "Macroscopically nonlocal quantum correlations", also restrict both parties to intensities, with resolution of order $N^\alpha$. They note that independent pairs are local at $\alpha=1/2$, and say that whether the independent-pair critical value equals $1/2$, or is even $0$, is open. They break locality at $\alpha=1/2$ with correlated sources. Our results concern one restricted party and do not settle their two-party question.

At the $\sqrt n$ scale, part 1 of Theorem 1 is close to known results on coarse averages. The referee lists the sources, and also places joint measurability, fluctuation algebras and gentle measurement of totals.

We used only elementary quantum central limit facts, from $n$th powers. The referee searched arXiv, Zenodo, GitHub and the web on 27 December 2026 and found no earlier example of Lemma 1, of the division into $n^{1/4}$ or nothing, or of the $x,z$ result. The searches are weak on wording and no citation lists were followed.

## Checks

[check_general.py](check_general.py) took 8 seconds on a free core and passed. The referee measured 2.4 minutes for an earlier version on a busy shared machine.

| Quantity | Method 1 | Method 2 |
|---|---|---|
| $x,y$ score, $n=5$, $t=0.6$ | spin sectors 1.914045 | full $2^n$ matrices 1.914045 |
| $x,y$ score, $t=0.70$, no noise, same bins, Bob's best response | sectors: 2.186, 2.203, 2.225 at $n=101,401,1201$ | oscillator limit 2.256, closed-form bound 2.083 |
| $x,z$ score, $t=0.3$, $s=0.2$ | sectors, $n=321$: 2.0951 | closed form 2.0946 |
| one-count shift, $t=0.5$ | $x$: $3.64/\sqrt n$ | $z$: 2 at every $n$ |
| group commutator power | general blocks 0.13536 | $e^{-2}=0.13534$ |

Convergence for $x,y$ is slow, because $j$ varies by order $\sqrt n$ and changes the effective commutator. The finite-$n$ values approach the limit from below here. The binning table was broadly reproduced by the referee's separate code.

## Status

- **Refereed once.** [REVIEW-GENERAL](REVIEW-GENERAL.md) re-derived every proof in the first version line by line. It found both main theorems correct and withdrew nothing. It asked for four corrections, which are applied here.
- **Refereed again:** the averaging over bin phases, the plateau proof, the two-halves step in Theorem 2, the corollary and its rewording were checked by a second, fresh referee in [REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md). All correct. Phase averaging, two halves and corollary: worked out again, with independent code. Plateau: read only. The three clarifying sentences added afterwards have not been re-read.
- **Prior work not fully settled.** Momont–Verbeure–Zagrebnov (J. Stat. Phys. 89, 1997) and Verbeure (2011) chapter 6 could not be opened. Second-hand accounts suggest their hypotheses exclude this case. Someone with library access should read them before any claim that no earlier example was found.
- **NUMERICAL only:** the binning table and the claim that weakly entangled pairs show no $x,y$ violation.
- **Weakest points.** The theorems are asymptotic, with no explicit constants in the general case. A nonzero mean commutator has only an upper bound and examples.
- No specialist has checked any of this.

## What remains open

- For which pure pairs does the $x,y$ plateau vanish completely? A proof of a local model for weakly entangled two-mode states, with all of Bob's measurements, would make the entanglement window exact.
- What is the exact Bell threshold in $s^2/(nr)$? We have a violation below about $0.053$ near maximal entanglement and none above $0.25$.
- When a mean commutator is nonzero, which mixed states keep a violation at square-root noise?
- Does the $1/r_n$ scale for $x,z$ hold from below in the intermediate range?
- Can Theorem 1 be made uniform over infinitely many questions, and what replaces it at bounded noise?
