# How good must each pair be when one side only counts?

Working proof · 27 December 2026 · AI-assisted, no specialist review. A second agent [refereed](REVIEW-ERRORS.md) the first version and rederived Theorems 1 to 4. Its corrections are applied here. A third agent ([REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md)) checked the steps rewritten afterwards. All were correct except the second bound of Theorem 1a, whose proof had a gap. It is now fixed by moving the noise to Bob, as that referee suggested; the fixed sentence has not been re-read.

**Short answer.** Take $n$ independent Bell pairs. Alice reads one total count, Bob may do anything. If each pair independently suffers depolarising noise with probability $p$, the evidence in one run of $n$ pairs tends to zero once $p\sqrt n\to\infty$, *even if Alice's counter is perfect*. A CHSH violation survives for large $n$ if $p\sqrt n$ is small enough. So for noise that hits every axis, the number of bad pairs a single run can absorb grows only like $\sqrt n$. That is a rate of growth. It is not a working number: see [the million-pair table](#what-it-means-for-a-million-pairs).

Noise with one clean, known axis is different. There a perfect counter sees a violation at **every** dephasing rate below total. If Alice uses two fixed perpendicular Pauli axes, one product rule for the noise on those two axes covers both cases.

**What this does not say.** It is a limit for independent Bell pairs, not for counting in general. [Gallego and Dakić](https://arxiv.org/pdf/2104.03988) ("Robustness" section and Appendix C, (C5)–(C9)) study a different source, where all the particles on each side share one collective entangled state. There loss or independent depolarising noise at a *fixed* rate only widens the readout, and they expect a violation to survive with both sides counting to order $\sqrt N$, if the widening is small enough. Evidence per run tending to zero also does not make the state classical. The pairs are still entangled at these error rates, and evidence from repeated runs adds up. [Foundations 04](../../../papers/foundations/foundations-04/) keeps evidence growing in proportion to $n$ below a fixed error rate of about 11%, because there Alice also makes a collective Pauli measurement instead of reading one count.

**What would have killed it.** A counter with $s=0$ reads whole numbers, so parity might have survived the errors. It does survive on an axis the noise leaves alone (Theorem 3). It does not when both axes are noisy (Theorems 1 and 2).

## Setting and results

As in [SPIN](../counts/SPIN.md): Alice reports $Y_a=J_a+N$, $N\sim N(0,s^2)$, now with $s=0$ allowed. Bob makes any joint measurement on all his halves. $K$ is the least mean relative entropy in bits to a single local model, over any finite question lists and any law of the questions. Every trial is kept.

**Noise.** Only what the noise does to Alice's counted observable matters. On axis $a$ write $p_a$ for the *replacement rate*: each of her answers is independently replaced by a fair coin with probability $p_a$. Equivalently each readout flips with probability $p_a/2$. We assume $p_a\le1$. If a flip is likelier than not, Alice inverts that axis first.

| Noise per pair | $p_x$ | $p_z$ |
|---|---|---|
| Depolarising (Werner), rate $p$, on either half | $p$ | $p$ |
| Independent readout flips, rate $e$ | $2e$ | $2e$ |
| Dephasing along $z$: total with probability $\eta$, or $Z$ with probability $\eta/2$ | $\eta$ | $0$ |
| Pauli errors $q_x,q_y,q_z$ | $2(q_y+q_z)$ | $2(q_x+q_y)$ |

Put $V_a=s^2+np_a/2$, the effective variance of the count on axis $a$.

| Result | Status |
|---|---|
| **1.** Depolarising, all axes at once: $K\le\sqrt3/(p\sqrt n)$ at every $s\ge0$, and $K\le 2\sqrt3\,\sqrt n/(s^2+pn)$ | PROVED here |
| **1a.** The same bounds for any unital noise that shrinks every axis by at least $1-p$ | PROVED here. First bound: written by the referee and author, checked by a third reader. Second bound: proof corrected after the third reader, not yet rechecked |
| **2.** Alice has just two fixed, perpendicular Pauli axes: $K\to0$ if $V_xV_z/n\to\infty$. With $s=0$ and $np_xp_z\ge1$, $K=O(1/(np_xp_z))$ | PROVED here |
| **3.** Converse for the same two axes: if $V_xV_z\le cn$ with $c$ small and both $p_a\le1-\delta$, CHSH stays above 2 by a fixed amount | PROVED here |
| **4.** Dephasing along $z$, all axes at once: $K=O((s^2\eta)^{-1/2})$ | PROVED, using one inequality from a recent preprint |
| **5.** Alice's loss: harmless at any fixed rate below one if Bob knows which are missing. Otherwise the $n^{-1/2}$ scale returns | PROVED here |
| **6.** Bob's gate errors: $O(n^{-1/2})$ per input qubit is necessary, $O(1/(n\log n))$ per gate is enough | PROVED here |
| Bob's simple circuit really needs about $n^{-3/4}$ per gate | CONJECTURE, small simulation |

The powers these give, for the largest tolerable error at fixed small violation:

| Situation | Tolerable size |
|---|---|
| Depolarising or readout flips, perfect counter | $p\sim n^{-1/2}$ |
| Depolarising, noisy counter | $p\sim n^{-1/2}$ and $s\sim n^{1/4}$ together |
| Dephasing along $z$, perfect counter | every fixed $\eta<1$ |
| Dephasing along $z$, noisy counter | $s\sim\min(n^{1/4},\eta^{-1/2})$ |
| Two fixed perpendicular Pauli axes, perfect counter | $p_xp_z\sim1/n$ |
| Alice's loss, Bob told | every fixed rate below one |
| Alice's loss, Bob not told | $n^{-1/2}$ |
| Bob's loss, even though he sees which are missing | $n^{-1/2}$ |

## Two reductions used throughout

**Give Bob the list of errors.** Draw the replaced set $R_a$ for each axis independently, before the questions, and put all of them in Bob's record. For each question the true law follows by Bob discarding this list and, when the noise acts on his side, moving it to Alice's by the transpose identity for the Bell state. (All the channels in the table are Pauli channels, so this is exact.) This is local processing, so $K$ for the real experiment is at most the average $K$ given the lists. The local model may share the lists too, since they do not depend on the questions. Only the marginal law for each question matters, so the joint law of $R_x$ and $R_z$ may be chosen freely.

**What is left.** With $M_a=|R_a|$, Alice's count is $J_a$ on the other $n-M_a$ perfect pairs plus $B_{M_a}$, a centred binomial: $M_a$ fair coins, independent of Bob. Write $b_M$ for its law.

We use $\mathbb E[1/(M+1)]\le1/((n+1)p)$ for $M\sim\mathrm{Bin}(n,p)$.

## 1. Depolarising noise

**Information lemma.** Let Alice's report be any fixed random function of the true count, $Y\sim W(\cdot\mid J_a)$, which may depend on her question. Then, averaging over the questions too,
$$
 K\le \mathbb E_{j,z}\, I(X;Y\mid j,z),\qquad X=m+j\sim\mathrm{Bin}(2j,(1+z)/2),\quad z\ \text{uniform on }[-1,1].
$$

*Proof.* Use the shared spin direction $(j,u)$ of [SPIN](../counts/SPIN.md). Bob samples his answer from his state given $(j,u)$. Alice sets $z=a\cdot u$, draws her own fresh count $m'$ from the binomial law above, and reports $Y\sim W(\cdot\mid m')$. SPIN shows that for fixed $a$ the pair (Bob's answer, $z$) can be generated from the true sharp count $m$, with $B$ and $z$ independent given $(j,m)$. Keep $(j,m,z,B,Y)$ in both laws. The true law gives $Y$ from $W(\cdot\mid m)$. The local law gives $Y$ from the mean of $W$ over $m$ given $(j,z)$. The relative entropy is the stated mutual information. Discard the latent variables. ∎

This never gives infinity, which is what a naive comparison of shifted binomials would do at $s=0$. For Gaussian noise it also sharpens SPIN to $K\le\tfrac12\log_2(1+\mathbb Ej/(3s^2))$.

**Theorem 1.** For depolarising rate $p>0$, every $s\ge0$ and all axes together,
$$
 K\le\frac{\sqrt3}{p\sqrt n}\quad\text{and}\quad K\le\frac{2\sqrt3\,\sqrt n}{s^2+pn}\ \text{bits}.
$$

*Proof.* Gaussian noise added later is local processing, so take $s=0$ first. Given $M$, the lemma applies to $n-M$ perfect pairs with $W$ adding $B_M$. Write $X$ as a sum of $2j$ independent bits $\xi_i$ of mean $q=(1+z)/2$. By the chain rule, and because adding the later independent bits only loses information,
$$
 I(X;X+B_M)\le\sum_i I(\xi_i;\xi_i+B_M)=2j\,I(\xi;\xi+B_M).
$$
This is concave in $q$ and symmetric about $q=\tfrac12$, so its maximum is at $q=\tfrac12$. There, given $\xi+B_M$ at its $k$th level, the chance that $\xi=1$ is $k/(M+1)$ with $k\sim\mathrm{Bin}(M+1,\tfrac12)$. Binary entropy obeys $h(x)\ge4x(1-x)$. Hence
$$
 I(\xi;\xi+B_M)\le 4\,\mathrm{Var}\!\left(\frac{k}{M+1}\right)=\frac1{M+1}.
$$
Since $\mathbb Ej\le(\sqrt{1+3n}-1)/2\le\sqrt{3n}/2$, averaging over $M$ gives $K\le\sqrt{3n}\,\mathbb E[1/(M+1)]\le\sqrt3/(p\sqrt n)$.

SPIN also gives $K\le\sqrt{3n}/(12s^2\ln2)$, since fewer perfect pairs only lower its right side. The smaller of two numbers $A,B$ is at most $2/(1/A+1/B)$, and $12\ln2/\sqrt3>1/\sqrt3$. ∎

**Theorem 1a (any unital noise on every axis).** Let independent one-qubit unital channels act on either half of each pair, all the same. Suppose the channel shrinks every Bloch vector by at least the factor $1-p$: $|Tr|\le(1-p)|r|$ for its real $3\times3$ matrix $T$. Then both bounds of Theorem 1 hold. If channels act on both halves, $T$ is the matrix of the combined channel moved to Alice's side. *Suggested by the referee. The proof below is our own and shorter. Checked by a second reader only: the referee and this file's author each derived it, and nobody independent of both has looked at it.*

*Proof.* Move the noise to Alice by the transpose identity, which preserves unitality and the shrinking factor. In the Heisenberg picture her one-qubit observable $a\cdot\boldsymbol\sigma$ becomes $\lambda_a\,a'\cdot\boldsymbol\sigma$ for some unit vector $a'$ and $0\le\lambda_a\le1-p$, since $T$ and its transpose have the same largest singular value. Write $\lambda_a=(1-p)\mu_a$ with $0\le\mu_a\le1$. Her count on question $a$ therefore has the law of a sharp count along $a'$ in which each answer flips independently, first with probability $p/2$, then with probability $(1-\mu_a)/2$. The first stage is depolarising noise of rate $p$, the same for every axis. The effect of the second on the total depends only on the total: $k$ pluses become $\mathrm{Bin}(k,(1+\mu_a)/2)+\mathrm{Bin}(n-k,(1-\mu_a)/2)$. So Alice can play the depolarised experiment with $a'$ in place of $a$ and randomise her total herself. That is local processing, which cannot raise $K$, and Theorem 1 covers any list of axes. This gives the first bound, since Gaussian error added afterwards is local processing. For the second, note that $\Lambda^T$ is a channel because $\Lambda$ is unital, so the whole noise can instead be moved to Bob. The noisy experiment is then local processing of the perfect one, SPIN's bound $\sqrt{3n}/(12s^2\ln2)$ holds, and the two combine as in Theorem 1. (An earlier version said only "Gaussian counter error is added last as before". That does not give the second bound, because Alice's randomisation acts on the total before the Gaussian is added. Gap found by the referee in REVIEW-GENERAL-ERRORS-2.) ∎

This uses only the smallest amount of noise on any axis, so it is not a product rule. It says nothing when one axis is clean ($p=0$). Nonunital noise such as energy relaxation is not covered.

## 2. Two axes with different noise

**Theorem 2.** Alice has just two questions, fixed perpendicular Pauli axes $c,d$ (either may be the cleaner). Let $\pi_d$ be the probability of the question $d$. In nats, given the lists,
$$
 K_{\mid M}\le\pi_d\left[\frac{0.6}{M_d}+\frac{n}{M_d(M_c+1)}\right]\quad(M_d\ge1),
 \qquad
 K_{\mid M}\le\frac{\pi_d\,n}{4s^2}\min\left\{\frac1{M_c+1},\frac1{8s^2}\right\}\quad(s>0).
$$
So with $s=0$ and $d$ the noisier axis,
$$
 K\le\frac{\pi_d}{\ln2}\left[\frac{1.2}{np_d}+\frac{2}{np_cp_d}+(1-p_d)^n\ln(n+1)\right],
$$
and in general $K\to0$ whenever $V_cV_d/n\to\infty$.

*Proof.* **The model.** Take Alice's halves outside $R_c$ and measure $J_c$ there unsharply, with Kraus operators $\sqrt{b_{M_c}(y-J_c)}$. The outcome $y$ has exactly the noisy law for question $c$, jointly with Bob's state. Then measure $J_d$ sharply on the halves outside $R_d$. Share both results, the lists and Bob's conditional state. Asked $c$, Alice says $y$. Asked $d$, she gives the second result plus a random number of her own, chosen below. Question $c$ is reproduced perfectly.

**The disturbance.** In the $J_c$ basis the first measurement multiplies matrix entries by $\beta(m-m')$, where $\beta(k)=\sum_x\sqrt{b(x)b(x+k)}$. This is a positive definite sequence with $\beta(0)=1$, so the disturbance is a rotation about $c$ by a random angle $\phi$ with $\mathbb E\cos\phi=\beta(1)$. Pairing neighbours, $b_M(x)$ and $b_M(x+1)$ are $\binom Mk2^{-M}$ and $\binom M{k+1}2^{-M}$. Their half sum is the $\mathrm{Bin}(M+1,\tfrac12)$ probability at $k+1$, and with $\epsilon=2(k+1)/(M+1)-1$ their geometric mean is $\sqrt{1-\epsilon^2}\ge1-\epsilon^2$ times that. As $\mathbb E\epsilon^2=1/(M+1)$,
$$
 \mathbb E(1-\cos\phi)\le\frac1{M_c+1}.
$$
With Gaussian noise the overlap is $e^{-1/(8s^2)}$ and $\mathbb E(1-\cos\phi)\le1/(8s^2)$. With both noises, use whichever is better, since the other can be added to the outcome afterwards.

**The cost.** Let $S$ be the set outside $R_d$. The true effects for question $d$ are $E_y=b_{M_d}(y-J_d^S)$. The local ones are averages over $\phi$ of $\gamma(y-J_\phi)$, where $J_\phi$ is $J_d^S$ with the spins outside $R_c$ rotated, and $\gamma$ is a normal law of variance $v=M_d/4$ restricted to the lattice of $b_{M_d}$. Relative entropy of the classical and quantum record bounds that of the data after any measurement by Bob, and it is jointly convex. Because $\ln\gamma$ is quadratic, and $b$ is centred with variance $v$,
$$
 \sum_y\tau\big(E_y[\ln E_y-\ln\gamma(y-J_\phi)]\big)
 =D(b_{M_d}\Vert\gamma)+\frac{\tau\big((J_d^S-J_\phi)^2\big)}{2v},
$$
with no commutation needed. The last trace is the number of rotated spins times $(1-\cos\phi)/2$, so the second term averages to at most $n/(M_d(M_c+1))$. With a Gaussian counter use $E_y=g_s(y-J_d)$ and $v=s^2$ for both laws, with the coins added afterwards. Then the first term is zero, which gives the second display.

**The lattice term, $D(b_M\Vert\gamma)\le0.6/M$.** Let $H_M$ be the entropy of $b_M$ in nats. By the calculation in Theorem 1, $H_{M+1}-H_M=\mathbb E[\ln2-h((1+\epsilon)/2)]$. The series of the bracket is $\epsilon^2/2+\sum_{k\ge2}\epsilon^{2k}/(2k(2k-1))\le\epsilon^2/2+0.194\,\epsilon^4$. Also $\mathbb E\epsilon^4\le3/(M+1)^2$ and $\tfrac12\ln(1+1/M)\ge1/(2(M+1))$. So $H_M-\tfrac12\ln M$ rises by at most $0.582/(M+1)^2$ per step. Its limit is $\tfrac12\ln(\pi e/2)$ by the local limit theorem. Summing, $H_M\ge\tfrac12\ln(\pi eM/2)-0.582/M$. By Poisson summation the normaliser of $\gamma$ is at most $\sqrt{2\pi v}\,(1+2\sum_{l\ge1}e^{-\pi^2Ml^2/2})$. This adds less than $0.015/M$. As $D(b_M\Vert\gamma)=-H_M+\ln Z+\tfrac12$, the claim follows. (Numerically the largest value of $M\,D$ is $0.065$.)

**Averaging.** Take $R_c,R_d$ independent and use $1/M\le2/(M+1)$. When $M_d=0$ let Alice instead report a uniform count, at cost at most $\ln(n+1)$. If $d$ is the noisier axis and $np_cp_d\ge1$ then $np_d\ge\sqrt n$, so the last term is at most $e^{-\sqrt n}\ln(n+1)$. Finally $V_cV_d/n$ is a sum of multiples of $s^4/n$, $s^2p_c$, $s^2p_d$ and $np_cp_d$. If it diverges, along any subsequence one of these diverges on a further subsequence. The first is handled by $n/(32s^4)$, the next two by $1/(4s^2p_c)$ and the same with axes exchanged, and the last by the display. ∎

For depolarising noise and two axes this gives $O(1/(np^2))$, better than Theorem 1 at the same threshold.

## 3. When a violation survives

**Theorem 3.** For every $\delta>0$ there are $c,\varepsilon,n_0>0$ such that $p_x,p_z\le1-\delta$, $V_xV_z\le cn$ and $n\ge n_0$ allow a two-setting CHSH value of at least $2+\varepsilon$. Bob needs no list of errors.

(a) **Both noises small compared with the spread.** Suppose $V_x/n\to0$, $V_z/n\to0$ and $V_xV_z\le n\,\delta_0^2/16$ with $\delta_0=0.01$. Then $\liminf S_n>2.10$. For equal axes this says $s^2+pn/2\le0.0025\sqrt n$.

*Proof.* Alice returns $f(\theta_aY_a)$ with $f=\operatorname{sign}\cos$ and $\theta_x\theta_z=4/\sqrt n$. Bob uses the cubic observables of SPIN, built from the noiseless $A=f(\theta_xJ_x)$ and $B=f(\theta_zJ_z)$. Choose $\theta_x^2=\min(\delta_0/V_x,\omega_n)$ with $\omega_n\to0$ slowly enough that $V_z\le\delta_0n\omega_n/16$ and $n\omega_n\to\infty$. Then $\theta_a\to0$, $n\theta_a^2\to\infty$ and $\theta_a^2V_a\le\delta_0$ on both axes. Noise replaces the first factor $U^k=e^{ik\theta_xJ_x}$ of SPIN's four-factor trace by its image under the channel. For each qubit this is $(1-p_x)$ times the old factor plus $p_x\cos(k\theta_x/2)I$. So the one-qubit trace becomes
$$
 (1-p_x)\,[\text{old value}]+p_x\cos(k\theta_x/2)\cos(h\theta_x/2)\cos((l+q)\theta_z/2).
$$
If $k+h$ or $l+q$ is not zero, both terms are at most $1-c'\theta^2$ for one of the two angles, and the $n$th power vanishes. If both are zero it is $(1-p_x)\big(1-2\sin^2\tfrac{k\theta_x}2\sin^2\tfrac{l\theta_z}2\big)+p_x\cos^2\tfrac{k\theta_x}2$. Its $n$th power is asymptotic to $\exp(-2k^2l^2-np_xk^2\theta_x^2/4)$. The Gaussian counter gives $\exp(-s^2k^2\theta_x^2/2)$. Together the noise factor is $\exp(-k^2d_x^2/2)$ with $d_x^2=\theta_x^2V_x\le0.01$. The rest of SPIN's proof is unchanged. Its polynomial approximation still works because the channel does not increase the normalised Hilbert–Schmidt norm. The two halves of the CHSH expression now have their own $d_x,d_z\le0.1$ and each obeys the old bound. ∎

(b) **One axis nearly clean, the other badly blurred.** Say $z$ is clean. Alice rounds her $z$ count to the nearest point of the *unbounded* lattice $\mathbb Z+n/2$, even when that lies outside the possible range, and returns the parity of the rounded value. Without noise this is the observable $\Pi=\sigma_z^{\otimes n}$ up to sign. On $x$ she returns the sign of the count, and a fair coin if it is zero. Since $\Pi J_x\Pi=-J_x$, the two noiseless observables anticommute. Noise turns them into exactly $\kappa\Pi$, with a constant $\kappa=(1-p_z)^n\sum_k(-1)^k\Pr(|N-k|<\tfrac12)\ge(1-p_z)^n(1-2\Pr(|N|>\tfrac12))$, and $g_n(J_x)$ with $g_n$ odd. Bob's best measurement gives
$$
 S=\tau|\kappa\Pi+g_n|+\tau|\kappa\Pi-g_n|=2\,\tau\sqrt{\kappa^2+g_n(J_x)^2}.
$$
Rounding on the unbounded lattice matters here. Clipping at the ends would make $\kappa$ depend on the count, and the square would no longer split. For $s$ bounded the limit replaces $g_n(J_x)$ by $g(\xi)=2\Phi\big(\xi(1-p_x)/\sqrt{1-(1-p_x)^2}\big)-1$ with $\xi$ standard normal. For $p_x\le1-\delta$ this exceeds 2 by a fixed amount when $\kappa$ is close enough to one.

*Joining (a) and (b).* Let $V_z\le V_x$ and $c\le\delta_0^2/16$. There must be a $v_1>0$ such that every large enough $n$ with $V_x\le v_1n$ gives $S>2.05$. If not, a diagonal sequence with $V_x/n\to0$ would contradict (a). For $V_x>v_1n$ we have $V_z\le c/v_1$. Take $c$ small enough to use (b). ∎

**Pure dephasing.** With $s=0$, $p_z=0$ and $p_x=\eta$, $\kappa=1$. A perfect counter violates CHSH at every $\eta<1$:

| $\eta$ | 0 | 0.11 | 0.3 | 0.6 | 0.9 |
|---|---|---|---|---|---|
| limiting CHSH value, parity on $z$, sign on $x$ | 2.828 | 2.498 | 2.290 | 2.097 | 2.006 |

This matches the single pair: a dephased Bell pair also violates CHSH at every $\eta<1$. The clean axis must be known, and resolved to one count. A counter whose error grows with $n$ loses this advantage at fixed $\eta$.

**Evidence.** A CHSH value $S$ with uniform questions gives $K\ge d_2(\tfrac12+S/8\,\Vert\,\tfrac34)$, as in SPIN. This is a fixed total, never a rate per pair.

## 4. Dephasing with every axis allowed

Could a third axis rescue Alice when $z$ and $x$ fail? No.

**Mean-square lemma.** Let the true effects be $q(y-J_a)$ with $q$ centred of variance $v$. Let a local model share the outcome $\omega$ of any measurement $G$ on Alice's halves, with Alice reporting $f_a(\omega)+N(0,v)$. Then in nats
$$
 D_a\le D(q\Vert N(0,v))+\frac{\varepsilon_a^2}{2v},\qquad
 \varepsilon_a^2=\tau\!\int (J_a-f_a(\omega))\,G(d\omega)\,(J_a-f_a(\omega)).
$$

*Proof.* The local effect is $\sigma_y=\int G(d\omega)\,g_v(y-f_a(\omega))$. Since $-\ln$ is operator convex and $G$ is normalised, the standard operator Jensen inequality gives $-\ln\sigma_y\le\int G(d\omega)(-\ln g_v(y-f_a(\omega)))$, which is quadratic in $y$. Multiply by $q(y-J_a)$, take the trace and integrate. ∎

**Theorem 4.** For $z$ dephasing with probability $\eta$, Gaussian counter error $s$ and $L=s^2\eta\ge1$, all axes together,
$$
 K\le\frac1{\ln2}\left(\frac{0.56}{\sqrt L}+\frac{2.5}{L}\right)\ \text{bits}.
$$
So for this noise evidence can persist only if $s=O(\eta^{-1/2})$. With SPIN's $s=O(n^{1/4})$ and Theorem 3 the scale $\min(n^{1/4},\eta^{-1/2})$ is settled for all axes, for $\eta$ bounded away from one.

*Proof.* Give Bob the $M$ dephased pairs and share their $z$ values. On an axis at angle $\theta$ to $z$, Alice's total noise is then the Gaussian plus $M$ independent biased coins, with known mean and variance $v_a=s^2+\tfrac M4\sin^2\theta$. By [Fang, Su, Wang and Wang, Theorem 2.1](https://arxiv.org/pdf/2610.35354) the coins are within mean-square distance 4 of a normal law of the same variance. This uses that each coin has range one, as in [BLOCKS](../counts/BLOCKS.md). Comparing equal Gaussians gives $D(q\Vert N(0,v_a))\le2/s^2$.

On the undephased halves measure $J_z$ with Gaussian Kraus operators of width $\Delta$, outcome $x$, and then do SPIN's $(j,u)$ measurement. Let $f_a=x\cos\theta+j\,u_\perp\sin\theta$, where $u_\perp$ is the component of $u$ along the part of $a$ perpendicular to $z$. A half turn about $z$ kills the cross term, so $\varepsilon_a^2=\cos^2\theta\,\Delta^2+\sin^2\theta\,\varepsilon_\perp^2$. The first step turns the spin about $z$ by a random angle with $\mathbb E(1-\cos\phi)\le1/(8\Delta^2)$. In sector $j$ the direction measurement has mean $\tfrac j{j+1}J$ and second moment $j^2/3$. Hence
$$
 \varepsilon_\perp^2=\mathbb E\Big[\frac j3+\frac{2j^2}3(1-\cos\phi)\Big]\le\frac{\sqrt{3n}}6+\frac n{16\Delta^2}.
$$
Since $v_a=\cos^2\theta\,s^2+\sin^2\theta\,(s^2+M/4)$, the lemma's second term is at most the larger of $\Delta^2/(2s^2)$ and $\varepsilon_\perp^2/(2(s^2+M/4))$. Take $\Delta^2=s^2/\sqrt{2L}$ and suppose $M\ge\eta n/2$. The first is $0.354/\sqrt L$. In the second, the $n/(16\Delta^2)$ part gives at most $0.354/\sqrt L$, and the $\sqrt{3n}/6$ part at most $0.205/\sqrt L$, because $s^2+\eta n/8\ge s\sqrt{\eta n/2}$. The event $M<\eta n/2$ has probability at most $e^{-\eta n/8}$. There use SPIN's bound $\sqrt{3n}/(12s^2)$. It covers this case because Bob can dephase his own half, so the dephased experiment is local processing of the perfect one. This costs at most $0.43/L$ in total. Finally $2/s^2\le2/L$. ∎

## 5. Loss, and which errors it helps to know about

**Alice's qubits lost, Bob told which.** Bob ignores the partners. What remains is $n-M$ perfect pairs. If lost particles count as minus, Alice's total also has an offset $-M/2$, which Bob knows. An offset only changes the phases of the Fourier coefficients. These cancel in SPIN's limiting trace, where only $k+h=l+q=0$ survives. So for any fixed loss rate $\ell<1$ the violation survives with $s\le0.05\,((1-\ell)n)^{1/4}$.

**Alice's qubits lost, Bob not told.** Say she reports half the difference of plus and minus. Then
$$
 K\le\frac{8\sqrt3}{\ell\sqrt n}+(n+1)e^{-n/8}\log_2(2n+1).
$$
*Proof.* Her report is a random function of the true count: thin the pluses and the minuses. Use the information lemma. In sector $j$ the $h=n/2-j$ plus and $h$ minus particles of the paired part give independent noise $T=\tfrac12(\mathrm{Bin}(h,1-\ell)-\mathrm{Bin}'(h,1-\ell))$. Each of the other $2j$ particles gives $\pm\tfrac12$ if present. A particle survives with probability $1-\ell$, so its contribution to the information is at most $(1-\ell)$ times that of a sign seen through $T$. That is largest for a fair sign, since $T$ is symmetric and the information is concave in the bias. There $1-h(x)\le(1-2x)^2$ bounds this by half of $\sum(P-Q)^2/(P+Q)$, where $P,Q$ are the laws of $T$ shifted by one. For $\mathrm{Bin}(h,1-\ell)$ shifted by one step this sum is at most $1/((h+1)\ell(1-\ell))$: write both laws as multiples of the $\mathrm{Bin}(h+1,1-\ell)$ probability, which is a weighted mean of the two. Its square root is a metric, and two half steps are needed, so the sum is at most four times larger. Thus $K_j\le4j/((h+1)\ell)$. For $j\le n/4$ use $h\ge n/4$ and $\mathbb Ej\le\sqrt{3n}/2$. Larger $j$ has probability at most $(n+1)e^{-n/8}$ and costs at most $\log_2(2n+1)$. ∎

The converse is as in Theorem 3(a) with $V=s^2+n\ell/4$. We expect other counting conventions for lost particles to change the constant only. We have not proved that.

**Bob's qubits lost.** He sees which are missing, but Alice's orphaned partners still enter her total as fair coins. This is exactly the heralded case behind Theorem 1, so $K\le\sqrt3/(\ell\sqrt n)$. Loss on the two sides is therefore not equivalent.

**What heralding buys.**

* A known Pauli error can be undone by Bob on his half. It does no harm at any rate.
* Known readout flips are also harmless for two axes. Flipping both $\sigma_x$ and $\sigma_z$ is conjugation by $\sigma_y$, which Bob can apply.
* A known *replaced* or fully dephased pair is not repaired. Theorems 1, 2 and 4 already give Bob that list. It improves the constant: the noise variance falls from about $np/2$ to $np/4$. It leaves every power alone.

## 6. Errors in Bob's circuit

**Necessary.** Suppose each of Bob's input qubits suffers depolarising noise of rate $\epsilon$ before it first interacts. Then $K\le\sqrt3/(\epsilon\sqrt n)$ *whatever perfect circuit follows*. Error correction or distillation by Bob alone cannot help. Theorem 1 already allows any measurement. This does not cover pairs distributed in a code that Alice also uses.

**Sufficient.** The circuit in [CIRCUIT](../counts/CIRCUIT.md) has $G=O(n\log n)$ gates. If each fails with probability at most $\epsilon$, independently of whether others do, a run is flawless with probability at least $1-G\epsilon$. Each correlator moves by at most $2G\epsilon$ and $S$ by at most $8G\epsilon$. So $\epsilon\le c/(n\log n)$ is enough. This is for faults that happen with a given probability. It does not cover small coherent errors in every gate.

**Between the two (CONJECTURE).** Most single faults are mild. A faulty adder at level $r$ of the counting tree shifts the count by up to $2^r$, and there are about $n/2^r$ adders there. Only shifts comparable with the period, about $n^{1/4}$, do full damage. The added variance is of order
$$
 \sum_r\frac n{2^r}\,\epsilon\sum_{i\le r}\min(4^i,\sqrt n)\sim\epsilon n^{5/4}.
$$
Asking for less than $\sqrt n$ gives $\epsilon\lesssim n^{-3/4}$. A simulation of classical bit flips in the tree fits this scaling from $n=2^8$ to $2^{16}$. It ignores phase errors and faults during uncomputation. Fault-tolerant gates inside Bob's lab would remove this requirement but not the $n^{-1/2}$ one on the arriving pairs.

## Numbers

[`check_errors.py`](check_errors.py) runs in under ten seconds. It checks the noisy CHSH value by two routes: full $2^n$ matrices for $n\le6$, and spin sectors for larger $n$. They agree to $10^{-14}$. The noisy trace factor is checked by exact product, Monte Carlo and the limit formula. The script also tests the simulator costs in Theorems 1, 2 and 4 directly.

Best Bob, perfect counter, depolarising noise. Alice returns the sign of $\cos(\alpha n^{-1/4}J_a+\varphi)$ on both axes:

| $p\sqrt n$ | $n=51$ | $n=101$ | $n=201$ |
|---|---|---|---|
| 0 | 2.597 | 2.597 | 2.597 |
| 0.05 | 2.322 | 2.286 | 2.254 |
| 0.1 | 2.161 | 2.125 | 2.098 |
| 0.15 | 2.057 | 2.033 | 2.021 |
| 0.2 | 2.011 | 2.00002 | 1.997 |

*How these were found.* The first version fixed the phase at zero and tried three periods, which understated the tests. The referee pointed out that a quarter-period phase, so that the sign changes at zero count, does better for odd $n$. We then scanned $\alpha$ in steps of $0.05$ to $0.1$ at phases $0$, $\pi/2$ and $\pi$. The phase $\pi/2$ won every time. We refined the period at that phase, including very long periods at $p\sqrt n=0.2$. Bob's best response is computed exactly for each choice. The table holds the best values found. They agree with the referee's separate search, which gave the same or slightly smaller numbers. At $p\sqrt n=0.2$ the best period is so long that the rule is just the sign of the count. The two scans differ there at $n=101$: the referee found nothing above 2, and we find an excess of $1.8\times10^{-5}$. This has no practical meaning.

So this family stops working near $p\sqrt n=0.15$ to $0.2$. The referee also improved Alice's rule step by step over all sign rules, for $n=21$, $51$ and $101$, and found nothing above 2 at $p\sqrt n\ge0.25$. That search can miss the best rule. All of this is NUMERICAL.

## What it means for a million pairs

Depolarising noise, perfect counter, one run of $n=10^6$ pairs. The growth law $\sqrt n=1000$ is **not** the number of bad pairs that can be tolerated.

| Statement | Mean number of bad pairs | Status |
|---|---|---|
| The proof of Theorem 3(a) gives CHSH above 2.10 | up to about 5 ($0.005\sqrt n$) | PROVED as $n\to\infty$. We have no explicit size from which it holds |
| The best tests we found still violate CHSH | up to about 150 to 200 | NUMERICAL, extrapolated from at most 201 pairs |
| Two perpendicular axes, equally likely: evidence below 0.01 bits per run | above about 12,000 | PROVED at this $n$, Theorem 2 |
| Any axes: evidence below 0.01 bits per run | above about 173,000 ($173\sqrt n$) | PROVED at this $n$, Theorem 1 |

Between about 200 and these last figures we know neither a working test nor a proof that none exists. The last two are how far our bounds reach, not where evidence stops. The exact cost of the same simulator was several times smaller than its bound in the cases checked.

## What others have

* [Bancal et al., §II C and Fig. 2(b)](https://arxiv.org/pdf/0810.0942) study many Werner pairs with **both** sides reading a total and voting. Numerically their tolerable noise falls as $1/n$, at most about one bad pair in total. Letting one side measure jointly raises that to $n^{-1/2}$, so the number of bad pairs can grow like $\sqrt n$. The $1/n$ law is their numerical finding for the strategies they tried.
* [Poh et al., §II C and Appendix A](https://arxiv.org/pdf/1704.00969) find the same $1/n$ law for parity binning, from the factor $V^n$: visibility at least $1-0.14/n$, so a fraction of one bad pair. They also remark that coloured noise with a cleaner basis is less harmful.
* [Patrick and Cabello, §II B](https://arxiv.org/pdf/2004.13443) let both sides read only intensities. They compute the best violation of their inequality at visibilities 0.95, 0.97 and 0.99. More noise removes it at large $N$, and at about 0.99 they find it significant for up to 15 particles. They give no scaling law.
* [Gallego and Dakić](https://arxiv.org/pdf/2104.03988) show why the source matters, as described at the top.
* [Scala and Lupo, abstract](https://arxiv.org/pdf/2608.26407) contrast flagged and unflagged loss for encoded states, with protocols surviving $O(\sqrt n)$ deletions. Their states, measurements and question differ. The shared power is not evidence of a common cause.

We found no earlier example of the $n^{-1/2}$ or product rule for this one-sided experiment. That rests on our two web searches, the referee's eight and the papers above, all on 27 December 2026. It is not a full citation search. The step from SPIN is short when the counter is noisy. What is not automatic is the perfect counter, where parity had to be excluded, and the two-axis rule.

## Weakest points

* Theorem 4 relies on a constant from a recent preprint. Any absolute constant in its place would leave the power unchanged.
* Theorem 3 joins its two regimes by a compactness argument, so its constants are not explicit.
* The product rule is proved only when Alice's two questions are fixed perpendicular Pauli axes. With more axes and $s=0$ we expect it for the two cleanest ones. That is a CONJECTURE. Tilted axes close to the cleanest one are not covered.
* Theorem 1a, the change to Theorem 3(b) and the added sentence in Theorem 4 were written after the first referee finished. A second referee ([REVIEW-GENERAL-ERRORS-2](REVIEW-GENERAL-ERRORS-2.md)) checked them. Theorem 1a's second bound needed the fix now in its proof, which has not been re-read.
* Errors are independent between pairs. Correlated errors could be much milder or much worse.

## What remains open

1. At $p=\lambda/\sqrt n$, is there a finite $\lambda$ beyond which *no* test shows evidence, or does a small violation always survive? For CHSH the searches above suggest a cut-off near $0.2$.
2. Does the product rule $V_1V_2\sim n$ for the two cleanest axes hold for every one-qubit noise channel and all axes together? Energy relaxation ($T_1$) on Bob's side is the natural first case. If Bob knows which qubits decayed, those pairs act like $z$ dephasing. If he does not, we have no upper bound that uses his ignorance.
3. Is $n^{-3/4}$ really the gate error Bob's circuit needs once phase errors and uncomputation are included, and can a better circuit approach $n^{-1/2}$?
4. If both sides only count, is the $1/n$ law of Bancal et al. a real limit for independent Bell pairs, or can they reach $n^{-1/2}$ too?
5. How much must Alice learn beyond one total to regain a constant tolerable error rate? Foundations 04 shows a collective Pauli measurement is enough.
